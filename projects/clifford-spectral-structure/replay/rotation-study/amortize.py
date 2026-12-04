"""Measured break-even for a known affine one-body sweep at the difficult N2 geometry."""
from random import Random
from time import perf_counter_ns
import gc
import json
from common import HERE,NativeSector,full,np,points,rotate
from csf import TotalSpin
from engine import Engine
from verify import row_cap,symmetric


class Sweep:
    def __init__(self,p,method):
        spin=method.endswith('+csf')
        route=Engine(len(p['h']),p['a'],p['b'],method.split('+')[0])
        h,g,_,bins,_=route.plan(p)
        n=len(route.a)*len(route.b)
        bins=bins or [np.arange(n)]
        # Common starting information: endpoints of h(t)=(1+t)h, with g fixed.
        native=NativeSector(len(h),p['a'],p['b'])
        ends=[symmetric(native.matrix(np.ascontiguousarray((1+t)*h),g)) for t in (-.02,.02)]
        self.bound=max(row_cap(mat,bins) for mat in ends)
        if self.bound>1e-9:
            bins=[np.arange(n)]
        self.sizes=list(map(len,bins))
        self.affine=[]
        spinor=TotalSpin(len(h),route.a,route.b) if spin else None
        for ix in bins:
            lo,hi=[mat[np.ix_(ix,ix)] for mat in ends]
            if spinor:
                for u in spinor.build(ix):
                    base=u@(u@lo).T
                    self.affine.append((base,u@(u@hi).T-base))
            else:
                self.affine.append((lo,hi-lo))

    def values(self,s,e):
        return np.sort(np.concatenate([np.linalg.eigvalsh(base+s*delta) for base,delta in self.affine]))+e


def main():
    p=next(x for x in points()['N2'] if x['r']==1.4)
    grid=np.linspace(0,1,128)
    reference=[full((.98+.04*s)*p['h'],p['g'],p['e'],p['a'],p['b']) for s in grid]
    rows=[];rng=Random(864930)
    modes=['whole','whole+csf','refined','refined+csf','lab','lab+csf']
    for rep in range(7):
        rng.shuffle(modes)
        for mode in modes:
            gc.collect()
            start=perf_counter_ns();bank=Sweep(p,mode);setup=(perf_counter_ns()-start)*1e-6
            ts=[];err=0.
            for s,ref in zip(grid,reference,strict=True):
                start=perf_counter_ns()
                out=bank.values(s,p['e'])
                ts.append((perf_counter_ns()-start)*1e-6)
                err=max(err,float(max(abs(out-ref))))
            assert err<1e-9
            rows.append(dict(rep=rep,method=mode,setup=setup,steps=ts,maxError=err,bound=bank.bound,sizes=bank.sizes))
        print('sweep',rep+1,flush=True)
    (HERE/'sweep.json').write_text(json.dumps(dict(t=(.04*grid-.02).tolist(),records=rows),indent=1)+'\n')


if __name__=='__main__':
    main()
