"""Cold guarded training versus the same snapshot solver and direct LAPACK."""
import gc
import json
from random import Random
from time import perf_counter_ns
import numpy as np
import pyscf
from scipy.linalg.lapack import dsyevx
from projector_bench import HERE,reference
from projector_bernstein_bench import snapshot_reference
from projector_online_probe import cohort
from projector_origin_bench import Lapack
from projector_response import SPAN,assemble,probe
from projector_two_sided_bench import errors
from balanced_inputs import chains,molecular
from rank_guard import before_training
from rank_screen import operators


def main():
    assert pyscf.lib.num_threads()==1
    rng=Random(45473)
    ts=np.random.default_rng(92844).uniform(-SPAN,SPAN,2048)
    cases={}
    molecule_cases=[next(iter(molecular())),next(item for item in chains(True) if '2.5@' in item[0])]
    for name,p,_ in molecule_cases:
        o=probe(p)
        runs=[]
        refs=reference(p,ts[::64],o)
        peak=0
        for _ in range(3):
            clocks={}
            for method in rng.sample(['guard','snapshot','direct'],3):
                gc.collect()
                start=perf_counter_ns()
                h,v=assemble(p)
                if method=='guard':
                    cert,solver=before_training(h,v,(1,5),lambda:snapshot_reference(h,v,o),deep=True)
                    assert solver is not None
                elif method=='snapshot':
                    solver=snapshot_reference(h,v,o)
                else:
                    solver=Lapack(h,v,o,dsyevx)
                costs=[]
                for i,t in enumerate(ts):
                    solver.values(t)
                    if i+1 in (1,128,2048):
                        costs.append(perf_counter_ns()-start)
                clocks[method]=costs
                peak=max(peak,max(max(errors(solver.values(t),r,op=True))
                                  for t,r in zip(ts[::64],refs,strict=True)))
            runs.append(clocks)
        assert peak<1e-6
        cases[name]=dict(cert=cert,runs=runs,peak=peak)
    blocked={}
    def reject():
        raise AssertionError('training a silently changed rank')
    name,p,_,_=next(item for item in cohort() if 'asf_r0p8000' in item[0])
    t0=perf_counter_ns()
    cert,solver=before_training(*assemble(p),(1,5),reject)
    assert solver is None and cert['ranks']=={1:2,5:6}
    blocked[name]=dict(cert=cert,ns=perf_counter_ns()-t0)
    name,h,v,_=next(item for item in operators('graphs') if 'davis' in item[0])
    t0=perf_counter_ns()
    cert,solver=before_training(h,v,(4,),reject)
    assert solver is None and cert['ranks']=={4:5}
    blocked[name]=dict(cert=cert,ns=perf_counter_ns()-t0)
    (HERE/'rank-guard.json').write_text(json.dumps(dict(cases=cases,blocked=blocked),indent=2)+'\n')


if __name__=='__main__':
    main()
