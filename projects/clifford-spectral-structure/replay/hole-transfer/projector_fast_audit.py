"""Normwise binary64 enclosures for the low-rank residual proof, with exact scalar tests."""
from fractions import Fraction as F
from math import sqrt
import numpy as np
from projector_response import CLUSTERS
from quadratic_checks import dyadic,add,subtract,product,trans,scale


UNIT=2.**-53
# Covers 4096 square/sum operations, sqrt and scalar envelope arithmetic.
INFLATE=1+2.**-36
TINY=1e-140


def up(v):
    return (v+TINY)*INFLATE


class Ball:
    """The represented matrix is within r in Frobenius norm of the center x."""
    def __init__(self,x,r=0.):
        self.x=x
        assert x.size<=4096 and np.isfinite(x).all() and np.max(abs(x))<1e100
        self.mag=up(sqrt(float(np.sum(x*x))))
        self.r=up(r)

    def T(self):
        return Ball(self.x.T,self.r)

    def plus(self,b,sign=1):
        return Ball(self.x+sign*b.x,self.r+b.r+4*UNIT*(self.mag+b.mag))

    def times(self,t):
        return Ball(t*self.x,abs(t)*(self.r+4*UNIT*self.mag))

    def mul(self,b):
        k=self.x.shape[1]
        absolute_product=abs(self.x)@abs(b.x)
        mag=up(sqrt(float(np.sum(absolute_product**2))))
        radius=self.mag*b.r+self.r*b.mag+self.r*b.r+4*(k+1)*UNIT*mag
        return Ball(self.x@b.x,radius)

    def upper(self,op=False):
        val=self.mag
        if op:
            a=abs(self.x)
            val=min(val,up(sqrt(float(a.sum(0).max()*a.sum(1).max()))))
        return F(up(val+self.r))


def residual_coefficients(h,v,ys,bs,zero,mul,plus,minus):
    for k in range(len(ys)+len(bs)-1):
        a=mul(h,ys[k]) if k<len(ys) else zero
        if 0<k<=len(ys):
            a=plus(a,mul(v,ys[k-1]))
        for j in range(max(0,k-len(bs)+1),min(k+1,len(ys))):
            a=minus(a,mul(ys[j],bs[k-j]))
        yield a


def fast_bounds(row,check_coefficients=False):
    a,models,lo,hi=row
    d=a['d']
    radius=max(abs(F(t)-F(a['mid']))/F(a['width']) for t in (lo,hi))
    ident=np.eye(len(d))
    h=Ball(a['h']).plus(Ball(a['v']).times(a['mid']))
    v=Ball(a['v']).plus(Ball(a['shift']*ident),-1).times(a['width'])
    u=Ball(a['u'])
    orth=u.T().mul(u).plus(Ball(ident),-1).upper()
    anchor_floor=1-orth
    assert anchor_floor>0
    eigres=h.mul(u).plus(u.mul(Ball(np.diag(d))),-1).upper()
    err=eigres/anchor_floor
    vnorm=v.upper(True)
    shift=radius*vnorm
    def compare(ub,pair,op=False):
        ints,bits=pair
        square=int((ints*ints).sum())
        if op:
            ai=abs(ints)
            square=min(square,int(ai.sum(0).max()*ai.sum(1).max()))
        assert ub**2>=F(square,1<<(2*bits))
    if check_coefficients:
        he=add(dyadic(a['h']),scale(dyadic(a['v']),F(a['mid'])))
        ve=scale(subtract(dyadic(a['v']),dyadic(a['shift']*ident)),F(a['width']))
        ue=dyadic(a['u'])
        compare(orth,subtract(product(trans(ue),ue),dyadic(ident)))
        compare(eigres,subtract(product(he,ue),product(ue,dyadic(np.diag(d)))))
        compare(vnorm,ve,True)
    caps=[]
    for sl,(y,b) in zip(CLUSTERS,models,strict=True):
        k=sl.stop-sl.start
        ys,bs=list(map(Ball,y)),list(map(Ball,b))
        zero=np.zeros_like(y[0])
        rem=list(residual_coefficients(h,v,ys,bs,Ball(zero),Ball.mul,Ball.plus,
                                       lambda x,z:x.plus(z,-1)))
        bounds=[r.upper() for r in rem]
        if check_coefficients:
            exact=residual_coefficients(he,ve,list(map(dyadic,y)),list(map(dyadic,b)),
                                        dyadic(zero),product,add,subtract)
            for ub,pair in zip(bounds,exact,strict=True):
                compare(ub,pair)
            ye=dyadic(y[0])
            compare(ys[0].T().mul(ys[0]).plus(Ball(np.eye(k)),-1).upper(),
                    subtract(product(trans(ye),ye),dyadic(np.eye(k))))
            compare(bs[0].plus(Ball(np.diag(d[sl])),-1).upper(),subtract(dyadic(b[0]),dyadic(np.diag(d[sl]))))
            for ball,mat in zip(ys[1:]+bs[1:],y[1:]+b[1:],strict=True):
                compare(ball.upper(),dyadic(mat))
        floor=1-ys[0].T().mul(ys[0]).plus(Ball(np.eye(k)),-1).upper()
        floor-=sum(radius**i*m.upper() for i,m in enumerate(ys[1:],1))
        gap=min(F(d[i])-F(d[i-1]) for i in (sl.start,sl.stop) if i)-err-shift
        gap-=bs[0].plus(Ball(np.diag(d[sl])),-1).upper()
        gap-=sum(radius**i*m.upper() for i,m in enumerate(bs[1:],1))
        if min(floor,gap)<=0:
            return None
        caps.append(sum(radius**i*r for i,r in enumerate(bounds))/(gap*floor))
    return [*caps,2*caps[0]+caps[1]]


def check_model(bank,verify=False):
    from projector_response import test_bounds
    checks=[]
    for row in bank.rows:
        if row is None:
            checks.append(None)
            continue
        caps=fast_bounds(row,verify)
        fallback=caps is None or max(caps)>=F(1,10**6)
        if fallback:
            a,models,lo,hi=row
            radius=max(abs(F(t)-F(a['mid']))/F(a['width']) for t in (lo,hi))
            caps=test_bounds(a,models,True,radius)
        assert caps is not None and max(caps)<F(1,10**6)
        checks.append(dict(exactFallback=fallback,bounds=[str(v) for v in caps]))
    return checks
