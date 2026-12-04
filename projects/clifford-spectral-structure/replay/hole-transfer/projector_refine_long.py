"""Paired long scans on distinct parameters; all reported prefixes include the setup cost."""
import gc
import gzip
import json
from random import Random
from time import perf_counter_ns
import numpy as np
import pyscf
from scipy.linalg.lapack import dsyevx
from projector_bench import HERE,grid
from projector_bernstein import Bernstein
from projector_refine import Refine
from projector_refine_bench import fields
from projector_origin_bench import Lapack
from projector_response import SPAN,assemble


def stream():
    start=10*grid()
    fine=np.linspace(-SPAN,SPAN,16385)
    rng=np.random.default_rng(35914)
    parts=[start]
    for stride in (4,2,1):
        add=fine[stride::2*stride].copy()
        rng.shuffle(add)
        parts.append(add)
    ts=np.concatenate(parts)
    assert len(set(ts))==len(ts)==16385
    return ts


def summarize(runs):
    horizons=[1,2049,4097,8193,16385]
    values={m:np.stack([r[m]['prep']+np.cumsum(r[m]['query']) for r in runs]) for m in runs[0]}
    costs={m:[float(np.median(a[:,k-1])) for k in horizons] for m,a in values.items()}
    pairs={}
    for reference in ('fixed','economical','subset'):
        pairs[reference]={}
        for m,a in values.items():
            delta=a-values[reference]
            above=np.flatnonzero(np.median(delta,axis=0)>=0)
            first=int(above[-1]+2) if len(above) else 1
            pairs[reference][m]=dict(sustained=first if first<=len(delta[0]) else None,
                                     wins=[int(sum(delta[:,k-1]<0)) for k in horizons])
    return dict(prefix=horizons,ms=costs,pairs=pairs)


def main():
    assert pyscf.lib.num_threads()==1
    rng=Random(54071)
    ts=stream()
    raw,cases={},{}
    methods=dict(subset=lambda h,v,o:Lapack(h,v,o,dsyevx),fixed=lambda h,v,o:Bernstein(h,v,o,4,True),
                 economical=lambda h,v,o:Refine(h,v,o,4,2,False,True),medium=lambda h,v,o:Refine(h,v,o,4,3,False,True),
                 deep=lambda h,v,o:Refine(h,v,o,4,4,False,True))
    for n,p,o in fields():
        if '2.5@' not in n:
            continue
        runs=[]
        for _ in range(5):
            order=list(methods)
            rng.shuffle(order)
            run={}
            for m in order:
                gc.collect()
                start=perf_counter_ns()
                solver=methods[m](*assemble(p),o)
                prep=(perf_counter_ns()-start)*1e-6
                elapsed=[]
                for t in ts:
                    tick=perf_counter_ns()
                    solver.values(t)
                    elapsed.append((perf_counter_ns()-tick)*1e-6)
                run[m]=dict(prep=prep,query=elapsed)
            runs.append(run)
        raw[n]=runs
        cases[n]=summarize(runs)
        print(n,{m:[round(x,1) for x in a] for m,a in cases[n]['ms'].items()},flush=True)
    (HERE/'projector-refine-long.json').write_text(json.dumps(dict(seed=54071,rounds=5,cases=cases),
                                                              indent=2,allow_nan=False)+'\n')
    with gzip.open(HERE/'projector-refine-long-times.json.gz','wt') as f:
        json.dump(dict(grid=ts.tolist(),cases=raw),f,separators=(',',':'),allow_nan=False)


if __name__=='__main__':
    main()

