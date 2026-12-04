"""Batch the same endpoint definiteness proof over a frozen, uniform parameter mesh."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import numpy as np
from projector_fast_audit import UNIT,up,residual_coefficients
from projector_gap_reuse import PAD,LIMIT,mesh,tree_certificate,Spectra
from projector_fences import LocalProof
from projector_response import Direct,Frames,CLUSTERS,SPAN,root_anchor,graph_model


def mags(x):
    return up(np.sqrt(np.sum(x*x,axis=(1,2))))


class Batch:
    """Independent Frobenius balls. The leading axis indexes parameter intervals."""
    def __init__(self,x,r=0.):
        self.x=np.asarray(x)
        assert self.x.ndim==3 and np.prod(self.x.shape[1:])<=4096
        assert np.isfinite(x).all() and np.max(abs(x))<1e100
        self.mag=mags(self.x)
        self.r=up(r)+np.zeros(len(x))

    def T(self):
        return Batch(self.x.swapaxes(1,2),self.r)

    def sub(self,l,r):
        return Batch(self.x[:,l:r,l:r],self.r)

    def mul(self,b):
        k=self.x.shape[-1]
        assert k<=64
        err=self.mag*b.r+self.r*(b.mag+b.r)+4*(k+1)*UNIT*mags(abs(self.x)@abs(b.x))
        return Batch(self.x@b.x,err)

    def plus(self,b,sign=1):
        return Batch(self.x+sign*b.x,self.r+b.r+4*UNIT*(self.mag+b.mag))

    def times(self,t):
        t=np.broadcast_to(t,(len(self.x),))
        return Batch(t[:,None,None]*self.x,abs(t)*(self.r+4*UNIT*self.mag))

    def upper(self):
        return up(self.mag+self.r)


def tiled(a,n):
    return Batch(np.broadcast_to(a,(n,*a.shape)))


def diagonal(d):
    return d[:,None,:]*np.eye(d.shape[1])


def spectrum(m):
    d,q=np.linalg.eigh(m.x)
    u=Batch(q)
    eye=tiled(np.eye(q.shape[1]),len(q))
    orth=u.T().mul(u).plus(eye,-1).upper()
    res=m.mul(u).plus(u.mul(Batch(diagonal(d))),-1).upper()
    assert np.all(orth<1)
    return d,[F(e)/(1-F(g)) for e,g in zip(res,orth,strict=True)]


def positive(m):
    p=2.**-26
    a=m.plus(tiled(p*np.eye(m.x.shape[1]),len(m.x)),-1)
    factors=np.zeros_like(a.x)
    ok=np.ones(len(a.x),dtype=bool)
    for i,entry in enumerate(a.x):
        try:
            factors[i]=np.linalg.cholesky(entry)
        except np.linalg.LinAlgError:
            ok[i]=False
    ll=Batch(factors)
    return ok & (a.plus(ll.mul(ll.T()),-1).upper()<p)


def inflated_sum(coeff,r):
    return sum(r**i*F(v) for i,v in enumerate(coeff))


def certify(h,v,anchors,models,radius):
    n=len(anchors)
    mids,widths,shifts=(np.array([a[k] for a in anchors]) for k in ('mid','width','shift'))
    eye=tiled(np.eye(len(h)),n)
    vel=tiled(v,n)
    hc=tiled(h,n).plus(vel.times(mids))
    step=vel.plus(eye.times(shifts),-1).times(widths)
    u=Batch(np.stack([a['u'] for a in anchors]))
    gram=u.T().mul(u)
    hu=u.T().mul(hc).mul(u)
    vu=u.T().mul(step).mul(u)
    accepted=np.ones(n,dtype=bool)
    records=[[] for _ in anchors]
    for band,(sl,budget) in enumerate(zip(CLUSTERS,[LIMIT/4,LIMIT*49/100],strict=True)):
        y,b=[[Batch(np.stack(entries)) for entries in zip(*(m[band][part] for m in models),strict=True)]
             for part in (0,1)]
        rem=residual_coefficients(hc,step,y,b,Batch(np.zeros_like(y[0].x)),Batch.mul,Batch.plus,
                                  lambda a,z:a.plus(z,-1))
        residual=np.stack([q.upper() for q in rem],axis=1)
        rank=sl.stop-sl.start
        orth=y[0].T().mul(y[0]).plus(tiled(np.eye(rank),n),-1).upper()
        yn=np.stack([q.upper() for q in y[1:]],axis=1)
        bn=np.stack([q.upper() for q in b[2:]],axis=1)
        margin=[]
        for i in range(n):
            floor=1-F(orth[i])-radius*inflated_sum(yn[i],radius)
            if floor<=0:
                accepted[i]=False
            tail=radius**2*inflated_sum(bn[i],radius)
            margin.append(tail+inflated_sum(residual[i],radius)/(floor*budget) if floor>0 else F(0))
        for z in (-float(radius),float(radius)):
            line=b[0].plus(b[1].times(z))
            sym=Batch((line.x+line.x.swapaxes(1,2))*.5)
            d,err=spectrum(sym)
            err=[x+F(y)+m for x,y,m in zip(err,line.plus(sym,-1).upper(),margin,strict=True)]
            for start,stop,sign in [(sl.stop,len(h),1)]+([(0,sl.start,-1)] if sl.start else []):
                cuts=[F(vals[-1])+e if sign==1 else F(vals[0])-e for vals,e in zip(d,err,strict=True)]
                q=np.nextafter(np.array(list(map(float,cuts))),np.inf*sign)
                assert all(sign*(F(a)-c)>=0 for a,c in zip(q,cuts,strict=True))
                m=hu.sub(start,stop).plus(vu.sub(start,stop).times(z))
                ok=positive(m.plus(gram.sub(start,stop).times(q),-1).times(sign))
                accepted &= ok
                for j,qj in enumerate(q):
                    records[j].append([z,start,stop,sign,float(qj)])
    return [dict(tests=x,bounds=['1/4000000','49/100000000','99/100000000']) if ok else None
            for ok,x in zip(accepted,records,strict=True)]


class Batched(Frames):
    def __init__(self,h,v,o,repair=False):
        Direct.__init__(self,h,v,o)
        self.rows,self.ends=[],[]
        anchors,models=[],[]
        self.count=Counter()
        self.digest=sha256()
        intervals=list(mesh(-SPAN,SPAN,6))
        for lo,hi in intervals:
            a=root_anchor(h,v,(lo+hi)*.5,(hi-lo)*.5)
            assert max(abs(F(t)-F(a['mid']))/F(a['width']) for t in (lo,hi))<=1+PAD
            s=a['u'].T@(a['step']@a['u'])
            m=[graph_model(a['d'],a['u'],s,sl,4) for sl in CLUSTERS]
            for y,b in m:
                for x in [*y,*b]:
                    self.digest.update(x.tobytes())
            anchors.append(a)
            models.append(m)
            self.ends.append(hi)
        self.proofs=certify(h,v,anchors,models,1+PAD)
        if repair:
            for i,c in enumerate(self.proofs):
                if c is None:
                    self.proofs[i]=tree_certificate(LocalProof(anchors[i],models[i]),anchors[i],
                                                    Spectra(),self.count,True)
        self.rows=[(a,m,*lr) if c is not None else None
                   for a,m,lr,c in zip(anchors,models,intervals,self.proofs,strict=True)]
        self.count.update(modelFull=len(anchors),endpointTests=6*len(anchors))

