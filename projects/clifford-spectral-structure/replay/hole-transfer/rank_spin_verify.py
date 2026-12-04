"""Bound inertia errors, independently check physical spin, and time the count query."""
from fractions import Fraction as F
import json
from random import Random
from time import perf_counter_ns
import numpy as np
from pyscf.fci.spin_op import contract_ss
from scipy.linalg import ldl
from projector_fast_audit import Ball
from rank_spin_line import SpinLine,cases,assemble,SPAN,HERE,add,scale,signature


class Fast(SpinLine):
    def __init__(self,h,v,n):
        super().__init__(h,v,n,sparse=True)
        self.fallback=0

    def count(self,t):
        if t not in self.counts:
            a,bits=add(self.reduced[0],scale(self.reduced[1],F(t)))
            x=np.ldexp(a.astype(float),-bits)
            assert np.isfinite(x).all() and np.max(abs(x))<1e100
            ball=Ball(x,float(np.linalg.norm(x))*2**-48+1e-140)
            d,q=np.linalg.eigh(x)
            q=Ball(q)
            delta=q.T().mul(q).plus(Ball(np.eye(len(d))),-1).upper()
            assert delta<1
            residual=ball.mul(q).plus(q.mul(Ball(np.diag(d))),-1).upper()
            error=residual+delta*(ball.upper()+F(max(abs(d))))
            if F(min(abs(d)))>error:
                self.counts[t]=(int(np.sum(d<0)),0)
            else:
                self.counts[t]=signature(a)
                self.fallback+=1
        return self.counts[t]


def approximate(h,v,n,method):
    z=np.fliplr(np.diag((-1.)**np.arange(n))).ravel()
    i=np.flatnonzero(z)[0]
    other=np.arange(len(z))!=i
    c=z[other]*z[i]
    def reduce(a):
        g=a-(z@a@z/n)*np.eye(len(z))
        term=np.outer(g[other,i],c)
        return g[other][:,other]-term-term.T+g[i,i]*np.outer(c,c)
    a,b=map(reduce,(h,v))
    def count(t):
        m=a+t*b
        if method=='eig':
            return int(np.sum(np.linalg.eigvalsh(m)<0))
        _,d,_=ldl(m,check_finite=False)
        diag=np.diag(d)
        neg=int(np.sum(diag<0))
        for j in np.flatnonzero(np.diag(d,1)):
            neg-=int(diag[j]<0)+int(diag[j+1]<0)
            neg+=int(np.sum(np.linalg.eigvalsh(d[j:j+2,j:j+2])<0))
        return neg
    return count


def main():
    archive=json.loads((HERE/'rank-spin-line.json').read_bytes())
    rng=Random(381135)
    ts=np.random.default_rng(242029).uniform(-SPAN,SPAN,33)
    out={}
    for name,p in cases():
        n=len(p['h'])
        h,v=assemble(p)
        c=archive[name]
        f=Fast(h,v,n)
        assert str(f.gap_cap)==c['gapCap']
        assert [f.count(t)[0] for t in (-SPAN,0.,SPAN)]==c['counts']
        assert max(abs(contract_ss(f.z.reshape(n,n),n,(n-1,1)).ravel()-n*(n+2)/4*f.z))<1e-12
        for hit in c['hits']:
            assert [f.count(hit[x])[0] for x in ('l','r')]==hit['counts']
        # Test whether an individual two-coordinate exchange also supplies an affine mode.
        twins=0
        for i in range(len(h)):
            for j in range(i):
                if all(a[i,i]==a[j,j] and np.count_nonzero(a[i]-a[j])==
                       np.count_nonzero((a[i]-a[j])[[i,j]]) for a in (h,v)):
                    twins+=1
        truth=[f.count(t)[0] for t in ts]
        runs=[]
        for rep in range(3):
            row={}
            for m in rng.sample(['cert','eig','ldl'],3):
                tick=perf_counter_ns()
                if m=='cert':
                    s=Fast(h,v,n)
                    call=lambda t:s.count(t)[0]
                else:
                    call=approximate(h,v,n,m)
                values=[]
                for t in ts:
                    values.append(call(t))
                    if len(values)==1:
                        first=perf_counter_ns()-tick
                row[m]=[first,perf_counter_ns()-tick]
                assert values==truth
            runs.append(row)
        out[name]=dict(twins=twins,integerFallbacks=f.fallback,checks=len(f.counts),runs=runs)
    (HERE/'rank-spin-verify.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    main()
