"""Prospective H8 field, matched query multisets, and a public N2 transfer control."""
import gc
import json
from hashlib import sha256
from pathlib import Path
from random import Random
from time import perf_counter_ns
import numpy as np
import pyscf
from scipy.linalg.lapack import dsyevx,dsyevr
from projector_bench import HERE
from projector_bernstein_bench import snapshot_reference
from projector_online import DEPTHS,MODEL_NS,PRICES,Online
from projector_origin_bench import Lapack
from projector_refine import Refine
from projector_refine_bench import external,heldout
from projector_response import SPAN,assemble


METHODS=('subset','evr','d2','d3','d4','d18','snap5','online')
HORIZONS=(1,128,512,1024,2048,4096,8192,16384,32768,65536)
SEED=912487
ROUNDS=3


def inputs():
    mixed=np.random.default_rng(SEED).uniform(-SPAN,SPAN,65536)
    assert len(set(mixed))==len(mixed)
    for name,p,o in heldout(15/16,'fifteen-sixteenths'):
        if '2.5@' in name:
            yield 'mixed',name,p,o,mixed
            yield 'edgeFirst',name,p,o,mixed[np.argsort(-abs(mixed))]
    for name,p,o in external():
        if 'n2_equi' in name:
            yield 'n2',name,p,o,mixed[:4096]


def make(method,h,v,o):
    if method=='online':
        return Online(h,v,o)
    if method=='snap5':
        return snapshot_reference(h,v,o)
    if method.startswith('d'):
        depth=int(method[1:])
        return Refine(h,v,o,4,depth,reuse=True,weyl=True,polish=depth==18)
    return Lapack(h,v,o,dsyevx if method=='subset' else dsyevr)


def measure(method,p,o,ts):
    elapsed=np.empty(len(ts),dtype=np.int64)
    charges=np.zeros_like(elapsed)
    gc.collect()
    start=perf_counter_ns()
    solver=make(method,*assemble(p),o)
    prep=perf_counter_ns()-start
    for i,t in enumerate(ts):
        solver.values(t)
        elapsed[i]=perf_counter_ns()-start
        if method=='online':
            charges[i]=solver.charge
    return elapsed,prep,charges,getattr(solver,'events',[])


def summarize(raw,tag):
    rows={}
    med={}
    for m in METHODS:
        times=np.stack([raw[f'{tag}_{rep}_{m}'] for rep in range(ROUNDS)])
        assert np.all(np.diff(times,axis=1)>0)
        med[m]=np.median(times,axis=0)
    fixed=METHODS[:-1]
    best=np.min([med[m] for m in fixed],axis=0)
    for k in HORIZONS:
        if k>len(best):
            break
        name=min(fixed,key=lambda m:med[m][k-1])
        rows[k]=dict(best=name,ms={m:round(med[m][k-1]*1e-6,3) for m in METHODS},
                     ratio=float(med['online'][k-1]/best[k-1]))
    worst=int(np.argmax(med['online']/best))
    return dict(prefix=rows,worstQuery=worst+1,worstRatio=float(med['online'][worst]/best[worst]))


def main():
    assert pyscf.lib.num_threads()==1
    order_rng=Random(SEED+1)
    raw={}
    cases={}
    for tag,name,p,o,ts in inputs():
        raw[tag+'_stream']=ts
        runs=[]
        for rep in range(ROUNDS):
            order=list(METHODS)
            order_rng.shuffle(order)
            prep={}
            for method in order:
                times,prep[method],charges,events=measure(method,p,o,ts)
                raw[f'{tag}_{rep}_{method}']=times
                if method=='online':
                    raw[f'{tag}_{rep}_charge']=charges
                    changes=events
            runs.append(dict(order=order,prepNs=prep,events=changes))
            print(tag,rep,[e['query'] for e in changes],flush=True)
        cases[tag]=dict(operator=name,runs=runs,stats=summarize(raw,tag))
    assert set(cases)=={'mixed','edgeFirst','n2'}
    np.savez_compressed(HERE/'projector-online-times.npz',**raw)
    files=['projector_online.py','projector_online_bench.py','projector_refine.py']
    record=dict(seed=SEED,rounds=ROUNDS,depths=DEPTHS,pricesNs=PRICES,modelNs=MODEL_NS,cases=cases,
                hashes={s:sha256((HERE/s).read_bytes()).hexdigest() for s in files})
    (HERE/'projector-online.json').write_text(json.dumps(record,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
