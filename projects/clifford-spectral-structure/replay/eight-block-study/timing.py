"""End-to-end and prefix costs, with the original uniform grid as the first 128 queries."""
from random import Random
from time import perf_counter_ns
import gc
import json
import platform
import sys
from model import GAP,HERE,inputs,np
from coverage import Certified
from pointgroup import PointGroup
sys.path.insert(0,str(GAP))
from bench import Family
from common import full
import pyscf,scipy


def grid():
    # Four rounds of nested refinements. The first round reproduces the old query stream.
    x=np.linspace(-1e-4,1e-4,509)
    return np.r_[x[::4],x[2::4],x[1::2]]


def run():
    p,v,offset=inputs()
    ts=grid()
    assert len(np.unique(ts))==509 and len(ts[:128])==128
    ref=[full(p['h']+t*v,p['g'],p['e']+t*offset,p['a'],p['b']) for t in ts]
    setup={
        'eight':lambda:PointGroup(p,v,1e-4,'ao8/csf'),
        'verified8':lambda:Certified(p,v),
        'verified2':lambda:Family(p,v,1e-4,'auto/csf'),
        'spin':lambda:Family(p,v,1e-4,'whole/csf'),
    }
    order=list(setup)
    rng=Random(73819)
    records=[]
    for rep in range(7):
        rng.shuffle(order)
        for name in order:
            gc.collect()
            start=perf_counter_ns()
            route=setup[name]()
            prep=(perf_counter_ns()-start)*1e-6
            if name=='verified8':
                assert route.accepted
            cost=[]
            error=0.
            for t,target in zip(ts,ref,strict=True):
                start=perf_counter_ns()
                w=route.values(t,p['e']+t*offset)
                cost.append((perf_counter_ns()-start)*1e-6)
                error=max(error,float(abs(w-target).max()))
            assert error<1e-9
            records.append(dict(rep=rep,method=name,setup=prep,steps=cost,error=error))
        print('round',rep+1,flush=True)
    curves={}
    stats={}
    for name in setup:
        rows=[r for r in records if r['method']==name]
        deltas=np.array([r['steps'] for r in rows])
        steady=float(np.median(np.median(deltas,axis=1)))
        deltas[:,0]+=[r['setup'] for r in rows]
        t=deltas.cumsum(1)
        curves[name]=t
        stats[name]=dict(first=float(np.median(t[:,0])),at128=float(np.median(t[:,127])),
                         total=float(np.median(t[:,-1])),steady=steady,
                         quartiles128=np.quantile(t[:,127],[.25,.75]).tolist(),
                         quartiles509=np.quantile(t[:,-1],[.25,.75]).tolist())
    pairs={}
    for name in ('eight','verified2','spin'):
        d=curves['verified8']-curves[name]
        negative=np.median(d,axis=0)<0
        pairs[name]=dict(sustained=next((i+1 for i in range(len(ts)) if negative[i:].all()),None),
                         wins128=int((d[:,127]<0).sum()),wins509=int((d[:,-1]<0).sum()))
    out=dict(grid=ts.tolist(),stats=stats,pairs=pairs,records=records,
             runtime=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                          pyscf=pyscf.__version__,threads=pyscf.lib.num_threads(),cpu=platform.processor()))
    (HERE/'timing.json').write_text(json.dumps(out,indent=1)+'\n')
    print(stats,pairs,flush=True)


if __name__=='__main__':
    run()
