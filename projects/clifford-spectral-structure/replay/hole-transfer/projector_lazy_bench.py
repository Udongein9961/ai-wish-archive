"""Paired first-use training and total cost on the archived 388-query experiment."""
from bisect import bisect_left
import gc
import gzip
import json
from random import Random
from time import perf_counter_ns
import numpy as np
import pyscf
from scipy.linalg.lapack import dsyevx,dsyevr
from projector_bench import HERE,grid,axial_dipole,reference,stats
from projector_two_sided_bench import inputs,errors
from projector_two_sided import ENDS,Moving,SPAN
from projector_origin_bench import Lapack
from projector_response import assemble
from projector_lazy import Routed


def benchmark(name,p,o,ts,off,methods,rng,rounds,grid_only=()):
    refs=reference(p,ts,o)
    offrefs=reference(p,off,o)
    runs,details=[],{}
    for rep in range(rounds):
        order=list(methods)
        rng.shuffle(order)
        run={}
        for mode in order:
            gc.collect()
            start=perf_counter_ns()
            solver=methods[mode](*assemble(p),o)
            prep=(perf_counter_ns()-start)*1e-6
            steps=[]
            worst=np.zeros(3)
            routes=[]
            for t,y in zip(ts,refs,strict=True):
                start=perf_counter_ns()
                out=solver.values(t)
                steps.append((perf_counter_ns()-start)*1e-6)
                if rep==0:
                    worst=np.maximum(worst,errors(out,y,mode in grid_only))
                    if hasattr(solver,'route'):
                        routes.append(solver.route)
            run[mode]=dict(prep=prep,query=steps)
            if rep==0:
                info=dict(peak=worst.tolist(),routes=routes)
                if getattr(solver,'pod',None) is not None:
                    info['trained']=[j for j,row in enumerate(solver.pod.rows) if row is not None]
                if hasattr(solver,'proofs'):
                    info['accepted']=[j for j,c in enumerate(solver.proofs) if c is not None]
                if hasattr(solver,'certificate_record'):
                    info['certificates']=solver.certificate_record()
                offpeak=np.max([errors(solver.values(t),y,mode in grid_only) for t,y in zip(off,offrefs,strict=True)],axis=0)
                assert np.isfinite(worst+offpeak).all()
                if mode in grid_only:
                    info['samplePass']=bool(max(worst)<1e-6 and max(offpeak)<1e-6)
                else:
                    assert max(worst)<1e-6 and max(offpeak)<1e-6
                info['offPeak']=offpeak.tolist()
                details[mode]=info
        runs.append(run)
    results=dict(methods=details,stats=stats([runs]))
    print(name,[(m,round(v[0],1),round(v[-1],1)) for m,v in results['stats']['ms'].items()],flush=True)
    return runs,results


def archive(stem,ts,off,rounds,seed,raw,details):
    (HERE/(stem+'.json')).write_text(json.dumps(dict(cases=details,rounds=rounds,seed=seed),
                                                indent=2,allow_nan=False)+'\n')
    with gzip.open(HERE/(stem+'-times.json.gz'),'wt') as f:
        json.dump(dict(grid=ts.tolist(),offgrid=off.tolist(),cases=raw),f,separators=(',',':'),allow_nan=False)


def main():
    assert pyscf.lib.num_threads()==1
    seed=46517
    rounds=7
    ts=10*grid()
    off=np.random.default_rng(70814).uniform(-SPAN,SPAN,193)
    rng=Random(seed)
    methods=dict(subset=lambda h,v,o:Lapack(h,v,o,dsyevx),evr=lambda h,v,o:Lapack(h,v,o,dsyevr),
                 frozen=lambda h,v,o:Moving(h,v,o,3,True,True),
                 shared=lambda h,v,o:Routed(h,v,o,'direct'),lazy25=lambda h,v,o:Routed(h,v,o,'lazy25'))
    old=json.loads((HERE/'projector-interior.json').read_bytes())['cases']
    raw,details={},{}
    for name,p in inputs():
        if name not in old:
            continue
        o,_=axial_dipole(p,name)
        raw[name],details[name]=benchmark(name,p,o,ts,off,methods,rng,rounds)
        d=details[name]['methods']
        assert d['lazy25']['accepted']==d['frozen']['accepted']==d['shared']['accepted']
        snap=set(old[name]['methods']['pod25']['accepted'])
        rejected=set(range(64))-set(d['frozen']['accepted'])
        assert set(d['lazy25']['trained'])==rejected
        expected=['moving' if bisect_left(ENDS,t) not in rejected else 'snapshot' if i in snap else 'direct'
                  for i,t in enumerate(ts)]
        assert d['lazy25']['routes']==expected
    archive('projector-lazy',ts,off,rounds,seed,raw,details)


if __name__=='__main__':
    main()

