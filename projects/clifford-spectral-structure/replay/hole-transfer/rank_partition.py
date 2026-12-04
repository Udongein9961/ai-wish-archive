"""Certify spectral cuts of a binary64 symmetric affine pencil before model training."""
from fractions import Fraction as F
import numpy as np
from projector_fast_audit import Ball
from projector_online_gap import negative_count
from projector_refine import velocity_slopes
from projector_response import SPAN


class Screen:
    def __init__(self,h,v,ritz=True,max_depth=10):
        assert h.shape==v.shape and 6<=len(h)<=64
        assert np.array_equal(h,h.T) and np.array_equal(v,v.T)
        self.h,self.v=Ball(h),Ball(v)
        self.ritz=ritz
        self.max_depth=max_depth
        self.eps=F(float(np.max(abs(h))))/10**12
        a,b=velocity_slopes(v)
        self.spread=b-a
        self.charts={}
        self.witnesses={}
        self.results={}

    def chart(self,t):
        if t not in self.charts:
            a=self.h.plus(self.v.times(t))
            d,q=np.linalg.eigh(a.x)
            basis=Ball(q)
            delta=basis.T().mul(basis).plus(Ball(np.eye(len(d))),-1).upper()
            assert delta<F(1,2)
            residual=a.mul(basis).plus(basis.mul(Ball(np.diag(d))),-1).upper()
            error=residual+delta*(a.upper()+F(float(max(abs(d)))))
            self.charts[t]=dict(d=d,q=basis,delta=delta,error=error)
        return self.charts[t]

    def local(self,k,l,r):
        mid=(l+r)*.5
        row=self.chart(mid)
        d,error=row['d'],row['error']
        left,right=F(l)-F(mid),F(r)-F(mid)
        reach=max(abs(left),abs(right))
        plain=F(d[k])-F(d[k-1])-2*error-reach*self.spread
        if plain>2*self.eps or not self.ritz:
            return plain,'weyl'
        if 'direction' not in row:
            q,delta=row['q'],row['delta']
            b=q.T().mul(self.v).mul(q)
            row['direction']=b.x
            row['velocityError']=F(b.r)+delta*(2+delta)*self.v.upper()
        b=row['direction']
        # Off-diagonal radii only INSIDE each Rayleigh quotient block.
        pieces=[]
        for sl in (slice(0,k),slice(k,None)):
            block=b[sl,sl]
            absolute=abs(block).copy()
            np.fill_diagonal(absolute,0.)
            pieces.append((d[sl],block.diagonal(),absolute.sum(axis=1)))
        gaps=[]
        for dt in (left,right):
            x=float(dt)
            a,s,rad=pieces[0]
            upper=max(a+x*s+abs(x)*rad)
            a,s,rad=pieces[1]
            lower=min(a+x*s-abs(x)*rad)
            gaps.append(F(lower)-F(upper))
        # n<=64. Covers the row sums, rounded dt, products and additions above.
        arithmetic=F(1,2**42)*(1+F(float(max(abs(d))))+reach*len(d)*F(float(np.max(abs(b)))))
        bound=min(gaps)-2*(error+reach*row['velocityError']+arithmetic)
        return (bound,'ritz') if bound>plain else (plain,'weyl')

    def witness(self,k):
        # Existence of a perturbation is certified at the exact binary center H.
        d=self.chart(0.)['d']
        if F(d[k])-F(d[k-1])>2*(self.eps+self.chart(0.)['error']):
            return None
        mid=(F(d[k])+F(d[k-1]))/2
        lo,hi=[F(float(mid+sign*self.eps*F(7,8))) for sign in (-1,1)]
        if not 0<hi-lo<2*self.eps:
            return None
        a,b=negative_count(self.h.x,lo),negative_count(self.h.x,hi)
        if a is not None and b is not None and a<k<b:
            return dict(bracket=[str(lo),str(hi)],counts=[a,b])

    def cut(self,k):
        if k in self.results:
            return self.results[k]
        leaves=[]
        def visit(l,r,depth):
            bound,method=self.local(k,l,r)
            if bound>2*self.eps:
                leaves.append([l,r,method,float(np.nextafter(float(bound),-np.inf))])
                return 'separated'
            if depth==0:
                proof=self.witness(k)
                if proof:
                    self.witnesses[k]=proof
                    return 'fragile'
            if depth==self.max_depth:
                return 'unknown'
            mid=(l+r)*.5
            status=visit(l,mid,depth+1)
            return visit(mid,r,depth+1) if status=='separated' else status
        status=visit(-SPAN,SPAN,0)
        self.results[k]=dict(status=status,leaves=leaves)
        return self.results[k]

    def plan(self):
        ranks={}
        for request in (1,5):
            rank=request
            while rank<len(self.h.x) and self.cut(rank)['status']=='fragile':
                rank+=1
            ranks[request]=(rank if rank<len(self.h.x) and self.cut(rank)['status']=='separated' else None)
        return dict(ranks=ranks,cuts=self.results,witnesses=self.witnesses,nodes=len(self.charts),eps=str(self.eps))
