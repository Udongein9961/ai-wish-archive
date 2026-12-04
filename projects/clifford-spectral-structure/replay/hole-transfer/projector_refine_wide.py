"""Full continuous coverage versus selective fallback at 131073 distinct queries."""
import gc
import gzip
import json
from random import Random
from time import perf_counter_ns
import numpy as np
import pyscf
from scipy.linalg.lapack import dsyevx
from projector_bench import HERE
from projector_refine import Refine
from projector_refine_long import stream
from projector_refine_bench import fields
from projector_origin_bench import Lapack
from projector_response import SPAN,assemble


def wide_stream():
    fine=np.linspace(-SPAN,SPAN,131073)
    rng=np.random.default_rng(89322)
    parts=[stream()]
    for stride in (4,2,1):
        a=fine[stride::2*stride].copy()
        rng.shuffle(a)
        parts.append(a)
    ts=np.concatenate(parts)
    assert len(set(ts))==len(ts)==131073
    return ts


def summarize(runs):
    horizons=[1,2049,16385,65537,131073]
    values={m:np.stack([row[m]['prep']+np.cumsum(row[m]['query']) for row in runs]) for m in runs[0]}
    delta=values['complete']-values['deep']
    later=np.flatnonzero(np.median(delta,axis=0)>=0)
    return dict(horizons=horizons,
                ms={m:[float(np.median(a[:,k-1])) for k in horizons] for m,a in values.items()},
                crossover=(int(later[-1]+2) if later.size and later[-1]+2<=131073
                           else None if later.size else 1),
                paired=[float(x) for x in delta[:,-1]])


def main():
    assert pyscf.lib.num_threads()==1
    ts=wide_stream()
    rng=Random(18682)
    methods=dict(subset=lambda h,v,o:Lapack(h,v,o,dsyevx),
                 deep=lambda h,v,o:Refine(h,v,o,4,4,reuse=True),
                 complete=lambda h,v,o:Refine(h,v,o,4,18,reuse=True,weyl=True))
    records,raw={},{}
    for n,p,o in fields():
        if '2.5@' not in n:
            continue
        runs=[]
        for rep in range(3):
            order=list(methods)
            rng.shuffle(order)
            run={}
            for mode in order:
                gc.collect()
                start=perf_counter_ns()
                solver=methods[mode](*assemble(p),o)
                prep=(perf_counter_ns()-start)*1e-6
                if mode=='complete':
                    assert all(i>=0 for i in solver.lookup)
                    if rep==0:
                        cert=solver.certificate_record()
                elapsed=[]
                for t in ts:
                    tick=perf_counter_ns()
                    solver.values(t)
                    elapsed.append((perf_counter_ns()-tick)*1e-6)
                run[mode]=dict(prep=prep,query=elapsed)
            runs.append(run)
        raw[n]=runs
        records[n]=dict(stats=summarize(runs),certificate=cert)
        print(n,records[n]['stats'],flush=True)
    (HERE/'projector-refine-wide.json').write_text(json.dumps(dict(cases=records,rounds=3,seed=18682),
                                                              indent=2,allow_nan=False)+'\n')
    with gzip.open(HERE/'projector-refine-wide-times.json.gz','wt') as f:
        json.dump(dict(grid=ts.tolist(),cases=raw),f,separators=(',',':'),allow_nan=False)


if __name__=='__main__':
    main()

