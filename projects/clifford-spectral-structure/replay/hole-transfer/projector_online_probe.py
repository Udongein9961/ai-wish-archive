"""Try one five-snapshot certificate before paying for dyadic retraining."""
import gc
import json
from fractions import Fraction
from random import Random
from time import perf_counter_ns
import numpy as np
import pyscf
from inputs import records
from projector_bench import HERE,reference
from projector_fast_audit import fast_bounds
from projector_online import Online
from projector_online_bench import make
from projector_refine_bench import heldout
from projector_response import SPAN,assemble,probe
from projector_transfer import Snapshots
from projector_two_sided_bench import errors


class Probed:
    def __init__(self,h,v,o):
        self.base=Online(h,v,o)
        self.args=(h,v,o)
        self.active=self.base.values
        self.trial=None
        self.trial_ns=0
        self.attempted=False

    def values(self,t):
        if not self.attempted and self.base.count==32:
            start=perf_counter_ns()
            self.attempted=True
            candidate=Snapshots(*self.args,max_depth=0)
            row=candidate.rows[0]
            caps=fast_bounds(row) if row is not None else None
            if caps is not None and max(caps)<Fraction(1,10**6):
                self.trial=candidate
                self.active=candidate.values
                self.base.training.close()
            self.trial_ns=perf_counter_ns()-start
        return self.active(t)


def cohort():
    for row,path,group in records():
        if row['active_spatial_orbitals']==6:
            with np.load(path,allow_pickle=False) as f:
                p=dict(h=f['one_body_integrals'],g=f['two_body_integrals'],e=f['core_constant'].item(),a=5,b=1)
            yield row['id'],p,probe(p),group
    for name,p,o in heldout(15/16,'fifteen-sixteenths'):
        if '2.5@' in name:
            yield name,p,o,'H8'


def main():
    assert pyscf.lib.num_threads()==1
    seed=138955
    ts=np.random.default_rng(seed).uniform(-SPAN,SPAN,2048)
    horizons=[1,32,33,128,512,2048]
    cases={}
    rng=Random(seed+1)
    for name,p,o,group in cohort():
        methods=['subset','snap5','online','probed']
        runs=[]
        # Include boundary and near-boundary positions as well as random interior points.
        probes=np.r_[[-SPAN,SPAN,0.],ts[::64]]
        refs=reference(p,probes,o)
        for rep in range(3):
            order=rng.sample(methods,len(methods))
            times={}
            for method in order:
                elapsed=np.empty(len(ts),dtype=np.int64)
                gc.collect()
                start=perf_counter_ns()
                args=(*assemble(p),o)
                solver=Probed(*args) if method=='probed' else make(method,*args)
                for k,t in enumerate(ts):
                    solver.values(t)
                    elapsed[k]=perf_counter_ns()-start
                times[method]=elapsed[np.array(horizons)-1].tolist()
                if method=='probed':
                    accepted=solver.trial is not None
                    trial_cost=solver.trial_ns
                    if rep==0:
                        exact=solver.trial.audit()[0] if accepted else None
                        peak=np.max([errors(solver.values(t),ref,op=True)
                                     for t,ref in zip(probes,refs,strict=True)],axis=0).tolist()
                        if accepted:
                            assert max(peak)<1e-6
            runs.append(dict(ns=times,order=order,trialNs=trial_cost,accepted=accepted))
        assert all(r['accepted']==accepted for r in runs)
        stats={m:np.median([r['ns'][m] for r in runs],axis=0)*1e-6 for m in methods}
        cases[name]=dict(group=group,runs=runs,accepted=accepted,exact=exact,peak=peak,
                         ms={m:s.tolist() for m,s in stats.items()})
        print(name,accepted,round(stats['online'][-1],1),round(stats['probed'][-1],1),flush=True)
    assert len(cases)==31
    (HERE/'projector-online-probe.json').write_text(json.dumps(dict(seed=seed,horizons=horizons,
        nprobes=len(probes),cases=cases),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
