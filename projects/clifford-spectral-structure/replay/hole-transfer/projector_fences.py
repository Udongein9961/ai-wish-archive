"""Refine the spectral separation proof while keeping the same discarded graph frame."""
import gc
import gzip
import json
from fractions import Fraction as F
from random import Random
from time import perf_counter_ns
import numpy as np
from projector_response import (SPAN,CLUSTERS,BUDGET,Direct,Frames,assemble,graph_model,root_anchor)
from projector_fast_audit import Ball,residual_coefficients
from projector_transfer import half_field
from projector_bench import HERE,cases,grid,axial_dipole,reference,stats


def eigen_enclosure(matrix):
    d,u=np.linalg.eigh(matrix.x)
    u=Ball(u)
    floor=1-u.T().mul(u).plus(Ball(np.eye(len(d))),-1).upper()
    assert floor>0
    err=matrix.mul(u).plus(u.mul(Ball(np.diag(d))),-1).upper()/floor
    return [F(x) for x in d],err


class LocalProof:
    def __init__(self,a,models):
        self.h=Ball(a['h']).plus(Ball(a['v']).times(a['mid']))
        self.v=Ball(a['v']).plus(Ball(a['shift']*np.eye(len(a['d']))),-1).times(a['width'])
        self.slope=self.v.upper(True)
        self.groups=[]
        for sl,(y,b) in zip(CLUSTERS,models,strict=True):
            ys,bs=list(map(Ball,y)),list(map(Ball,b))
            rem=residual_coefficients(self.h,self.v,ys,bs,Ball(np.zeros_like(y[0])),
                                      Ball.mul,Ball.plus,lambda x,z:x.plus(z,-1))
            gram=ys[0].T().mul(ys[0]).plus(Ball(np.eye(sl.stop-sl.start)),-1)
            self.groups.append((bs,[r.upper() for r in rem],gram.upper(),
                                [q.upper() for q in ys[1:]],[m.upper() for m in bs[1:]]))

    def bounds(self,l,r):
        z=(l+r)*.5
        # Extend each proof cell slightly past both floating dyadic endpoints.
        eta=F((r-l)*.5)+F(1,2**45)
        radius=abs(F(z))+eta
        h,eh=eigen_enclosure(self.h.plus(self.v.times(z)))
        caps=[]
        for sl,(bs,res,gram,ys,bslope) in zip(CLUSTERS,self.groups,strict=True):
            at=bs[-1]
            for b in reversed(bs[:-1]):
                at=b.plus(at.times(z))
            sym=Ball((at.x+at.x.T)*.5)
            mu,em=eigen_enclosure(sym)
            sep=h[sl.stop]-mu[-1]
            if sl.start:
                sep=min(sep,mu[0]-h[sl.start-1])
            bdiff=at.plus(sym,-1).upper()+eta*sum(i*radius**(i-1)*m for i,m in enumerate(bslope,1))
            gap=sep-eh-em-eta*self.slope-bdiff
            floor=1-gram-sum(radius**i*v for i,v in enumerate(ys,1))
            if min(gap,floor)<=0:
                return None
            caps.append(sum(radius**i*v for i,v in enumerate(res))/(gap*floor))
        return [*caps,2*caps[0]+caps[1]]


class Refined(Frames):
    def __init__(self,h,v,o):
        super().__init__(h,v,o,4,6)
        # This experiment is restricted to the four previously all-direct inputs.
        assert all(r is None for r in self.rows)
        self.proofs=[]
        for i,(lo,hi) in enumerate(zip([-SPAN]+self.ends[:-1],self.ends,strict=True)):
            a=root_anchor(h,v,(lo+hi)*.5,(hi-lo)*.5)
            rad=max(abs(F(t)-F(a['mid']))/F(a['width']) for t in (lo,hi))
            assert rad<=1+F(1,2**45)
            s=a['u'].T@(a['step']@a['u'])
            models=[graph_model(a['d'],a['u'],s,sl,4) for sl in CLUSTERS]
            assert all(m is not None for m in models)
            proof=LocalProof(a,models)
            cells=[]
            def visit(l,r,depth):
                bounds=proof.bounds(l,r)
                if bounds is not None and max(bounds)<F(1,10**6):
                    cells.append(dict(lo=l,hi=r,caps=list(map(str,bounds))))
                    return True
                mid=(l+r)/2
                return depth<4 and visit(l,mid,depth+1) and visit(mid,r,depth+1)
            if visit(-1.,1.,0):
                self.rows[i]=(a,models,lo,hi)
                self.proofs.append(cells)
            else:
                self.proofs.append(None)


def main():
    rng=Random(31071)
    ts=grid()*10
    records,raw={},{}
    for tag,name,p,_ in [*cases(),*half_field()]:
        if '@' not in name or not any(d+'@' in name for d in ('2.1','2.5')):
            continue
        o,_=axial_dipole(p,name)
        ref=reference(p,ts,o)
        runs=[]
        for rep in range(3):
            modes=['subset','refined']
            rng.shuffle(modes)
            run={}
            for mode in modes:
                gc.collect()
                start=perf_counter_ns()
                cls=Refined if mode=='refined' else Direct
                solver=cls(*assemble(p),o)
                prep=(perf_counter_ns()-start)*1e-6
                steps=[]
                peak=np.zeros(3)
                for t,y in zip(ts,ref,strict=True):
                    start=perf_counter_ns()
                    a,b,s=solver.values(t)
                    steps.append((perf_counter_ns()-start)*1e-6)
                    if rep==0:
                        peak=np.maximum(peak,[np.linalg.norm(a-y[0]),np.linalg.norm(b-y[1]),abs(s-y[2])])
                assert np.isfinite(peak).all() and max(peak)<BUDGET
                run[mode]=dict(prep=prep,query=steps)
                if mode=='refined' and rep==0:
                    records[name]=dict(ends=solver.ends,proofs=solver.proofs,peak=peak.tolist())
            runs.append(run)
        raw[name]=runs
        records[name]['stats']=stats([runs])
        print(name,sum(v is not None for v in records[name]['proofs']),flush=True)
    assert len(records)==4
    (HERE/'projector-fences.json').write_text(json.dumps(dict(cases=records,seed=31071,rounds=3),
                                                         indent=2,allow_nan=False)+'\n')
    with gzip.open(HERE/'projector-fences-times.json.gz','wt') as f:
        json.dump(dict(grid=ts.tolist(),cases=raw),f,separators=(',',':'),allow_nan=False)


if __name__=='__main__':
    main()
