"""Paired single-thread timing, independent state reference, and misacceptance tests."""
import gc
import gzip
import json
import platform
from bisect import bisect_left
from random import Random
from time import perf_counter_ns
from hashlib import sha256
import numpy as np
import pyscf
import scipy
from scipy.linalg import eigh
from projector_gap_reuse import Frozen,mesh
from projector_endpoint_batch import Batched
from projector_fences import Refined
from projector_bench import HERE,cases,grid,axial_dipole,reference,stats
from projector_transfer import half_field
from projector_response import (Direct,SPAN,CLUSTERS,assemble,root_anchor,graph_model,
                                polynomial,orth_output,output)


class EVX(Direct):
    def values(self,t):
        _,u=eigh(self.h+t*self.v,driver='evx',subset_by_index=(0,4),check_finite=False)
        return output(u[:,:1],u[:,1:],self.o)


def frozen_failures(h,v,o,ts,refs):
    unsafe=[]
    margins=[]
    digest=sha256()
    for j,(lo,hi) in enumerate(mesh(-SPAN,SPAN,6)):
        a=root_anchor(h,v,(lo+hi)*.5,(hi-lo)*.5)
        step=a['u'].T@(a['step']@a['u'])
        models=[graph_model(a['d'],a['u'],step,sl,4) for sl in CLUSTERS]
        for y,b in models:
            for x in [*y,*b]:
                digest.update(x.tobytes())
        worst=0.
        for i in np.flatnonzero(((ts>lo) if j else (ts>=lo))&(ts<=hi)):
            x=(ts[i]-a['mid'])/a['width']
            mat=orth_output(*(polynomial(m[0],x) for m in models),o)
            error=max(np.linalg.norm(mat[k]-refs[i][k],2) for k in range(2))
            error=max(error,abs(mat[-1]-refs[i][-1]))
            worst=max(worst,error)
            if error>1e-6:
                unsafe.append([int(i),j])
        margins.append(worst)
    return unsafe,margins,digest.hexdigest()


def main():
    assert pyscf.lib.num_threads()==1
    ts=grid()*10
    rng=Random(904318)
    raw,cards={},{}
    old=json.loads((HERE/'projector-checked.json').read_bytes())
    for _,name,p,_ in [*cases(),*half_field()]:
        if not any(d+'@' in name for d in ('2.1','2.5')):
            continue
        o,_=axial_dipole(p,name)
        refs=reference(p,ts,o)
        unsafe,peaks,digest=frozen_failures(*assemble(p),o,ts,refs)
        assert len(unsafe)==old['cases'][name]['checks']['graph']['discarded']['pointsOverBudget']
        runs,results=[],{}
        methods=dict(subset=Direct,evx=EVX,original=Refined,
                     fresh=lambda h,v,o:Frozen(h,v,o,'fresh'),
                     reuse=lambda h,v,o:Frozen(h,v,o,'reuse'),
                     scalar=lambda h,v,o:Frozen(h,v,o,'endpoint'),
                     batch=Batched,repair=lambda h,v,o:Batched(h,v,o,True))
        for rep in range(5):
            order=list(methods)
            rng.shuffle(order)
            run={}
            for mode in order:
                gc.collect()
                start=perf_counter_ns()
                solver=methods[mode](*assemble(p),o)
                prep=(perf_counter_ns()-start)*1e-6
                times=[]
                worst=np.zeros(3)
                for t,ref in zip(ts,refs,strict=True):
                    start=perf_counter_ns()
                    a,b,s=solver.values(t)
                    times.append((perf_counter_ns()-start)*1e-6)
                    if rep==0:
                        worst=np.maximum(worst,[np.linalg.norm(a-ref[0]),np.linalg.norm(b-ref[1]),abs(s-ref[2])])
                run[mode]=dict(prep=prep,query=times)
                if rep==0:
                    assert max(worst)<1e-6 and np.isfinite(worst).all()
                    results[mode]=dict(peak=worst.tolist())
                    if hasattr(solver,'proofs'):
                        if hasattr(solver,'digest'):
                            assert solver.digest.hexdigest()==digest
                        accepted=[i for i,c in enumerate(solver.proofs) if c is not None]
                        assert all(j not in accepted for _,j in unsafe)
                        results[mode].update(accepted=accepted,counts=dict(getattr(solver,'count',{})),
                                             fallbackQueries=sum(bisect_left(solver.ends,t) not in accepted for t in ts))
                        if mode in ('batch','repair','reuse'):
                            results[mode]['proofs']=solver.proofs
            runs.append(run)
        assert results['scalar']['accepted']==results['batch']['accepted']
        assert results['original']['accepted']==results['fresh']['accepted']==results['reuse']['accepted']
        raw[name]=runs
        cards[name]=dict(forcedFailures=unsafe,forcedPeakByLeaf=peaks,modelHash=digest,
                         methods=results,stats=stats([runs]))
        print(name,{m:(len(r.get('accepted',[])),round(cards[name]['stats']['ms'][m][-1],1))
                    for m,r in results.items()},flush=True)
    assert len(cards)==4
    files=['projector_gap_reuse.py','projector_endpoint_batch.py','projector_reuse_bench.py',
           'projector_response.py','projector_fences.py','projector_fast_audit.py']
    summary=dict(rounds=5,seed=904318,cases=cards,numpy=np.__version__,scipy=scipy.__version__,
                 pyscf=pyscf.__version__,python=platform.python_version(),machine=platform.machine(),
                 hashes={f:sha256((HERE/f).read_bytes()).hexdigest() for f in files})
    (HERE/'projector-reuse.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    with gzip.open(HERE/'projector-reuse-times.json.gz','wt') as f:
        json.dump(dict(grid=ts.tolist(),cases=raw),f,separators=(',',':'),allow_nan=False)


if __name__=='__main__':
    main()

