"""Post-failure follow-up. Keep the second-order shift rather than discarding it."""
import gc
import json
from time import perf_counter_ns
from random import Random
from certificate import BUDGET,cap,corrected,norms,witness
from operators import HERE,blocks,matrix,np,propose
from common import full
from engine import Engine
from transfer import inputs


def solve(p,diagnostic=False):
    h,g,_,ix,mask = propose(p,'raw')
    mat=matrix(p,h,g)
    a,c,b=blocks(mat,ix)
    x,energies,info=witness(a,c,b)
    aa,cc,bound=corrected(a,c,b,x)
    if bound<=BUDGET or diagnostic:
        result=np.sort(np.r_[np.linalg.eigvalsh(aa),np.linalg.eigvalsh(cc)])+p['e']
    else:
        result=np.linalg.eigvalsh(mat)+p['e']
    report=dict(mask=mask,bound=bound)
    if diagnostic:
        report.update(rawBound=cap(a,c,b,x),nearCoupling=info['nearCouplingF'],angleBound=norms(x)[0])
    return result,report


if __name__=='__main__':
    old=json.loads((HERE/'transfer.json').read_bytes())
    rows={}
    rng=Random(928103)
    for name,p in inputs():
        if old[name]['route']!='whole':
            continue
        ref=full(p['h'],p['g'],p['e'],p['a'],p['b'])
        times=[]
        modes=['correction','whole','whole+csf']
        for rep in range(7):
            rng.shuffle(modes)
            for mode in modes:
                gc.collect()
                start=perf_counter_ns()
                if mode=='correction':
                    vals,_=solve(p)
                else:
                    vals=Engine(len(p['h']),p['a'],p['b'],mode).solve(p)
                times.append(dict(rep=rep,mode=mode,ms=(perf_counter_ns()-start)*1e-6))
                assert max(abs(vals-ref))<BUDGET
        trial,report=solve(p,diagnostic=True)
        err=float(max(abs(trial-ref)))
        assert err<=report['bound']+1e-12
        rows[name]=dict(**report,correctedError=err,discardError=old[name]['discardError'],timings=times)
        print(name,report['bound'],err,flush=True)
    (HERE/'corrected.json').write_text(json.dumps(rows,indent=1,allow_nan=False)+'\n')
