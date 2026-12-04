"""Fixed snapshot spaces and two-sided moving frames on the same frozen mesh."""
from bisect import bisect_left
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import numpy as np
from scipy.linalg.lapack import dsyevx
from projector_endpoint_batch import certify
from projector_fast_audit import Ball
from projector_fences import eigen_enclosure
from projector_gap_reuse import mesh,PAD,LIMIT
from projector_origin_bench import Lapack
from projector_response import SPAN,CLUSTERS,graph_model,orth_output

INTERVALS=list(mesh(-SPAN,SPAN,6))
ENDS=[b for _,b in INTERVALS]


def nodes(h,v):
    return [np.linalg.eigh(h+t*v) for t in [INTERVALS[0][0],*ENDS]]


def endpoint_leakage(h,v,t,node):
    d,u=node
    q=Ball(u)
    h0=Ball(h).plus(Ball(v).times(t))
    residual=h0.mul(q).plus(q.mul(Ball(np.diag(d))),-1).upper()
    orth=q.T().mul(q).plus(Ball(np.eye(len(d))),-1).upper()
    assert orth<1
    eig_error=residual/(1-orth)
    gap=F(d[5])-F(d[4])-eig_error
    return residual/gap if gap>0 else None


def width_bound(x,svd,k,left,right):
    # For any static rank-k trial space the discarded endpoint singular values
    # lower-bound the sum of squared out-of-space lengths across both nodes.
    if k>=x.shape[1] or left is None or right is None:
        return F(0)
    u,s,vt=svd
    a,b=Ball(u),Ball(vt.T)
    ident=Ball(np.eye(len(s)))
    oa=a.T().mul(a).plus(ident,-1).upper()
    ob=b.T().mul(b).plus(ident,-1).upper()
    assert max(oa,ob)<1
    data=Ball(x)
    err=data.plus(a.mul(Ball(np.diag(s))).mul(b.T()),-1).upper()
    tail=(1-oa)*(1-ob)*F(s[k])-err
    return max(F(0),(tail-left-right)/(F(3,2)*data.upper()))


def symmetric(a):
    return (a+a.T)*.5


def fixed_certificate(h,v,q,kh,kv,lo,hi):
    mid,width=(lo+hi)*.5,(hi-lo)*.5
    h0,vel,qb=Ball(h),Ball(v),Ball(q)
    k0,k1=Ball(kh),Ball(kv)
    resid=h0.mul(qb).plus(qb.mul(k0),-1)
    slope=vel.mul(qb).plus(qb.mul(k1),-1)
    r=resid.plus(slope.times(mid),1).upper()+F(width)*(1+PAD)*slope.upper()
    floor=1-qb.T().mul(qb).plus(Ball(np.eye(q.shape[1])),-1).upper()
    if floor<=0:
        return None
    d,err=eigen_enclosure(h0.plus(vel.times(mid)))
    mu,em=eigen_enclosure(k0.plus(k1.times(mid)))
    drift=err+em+F(width)*(1+PAD)*(vel.upper(True)+k1.upper(True))
    gaps=[d[1]-mu[0]-drift,min(mu[1]-d[0],d[5]-mu[4])-drift]
    if min(gaps)<=0:
        return None
    da,db=(r/(floor*g) for g in gaps)
    cap=2*da+db
    return [str(da),str(db),str(cap)] if cap<LIMIT else None


class Fixed:
    def __init__(self,h,v,o,rank=8,checked=True):
        self.direct=Lapack(h,v,o,dsyevx)
        self.o=o
        training=nodes(h,v)
        leakage=[endpoint_leakage(h,v,t,n) for t,n in zip([-SPAN,*ENDS],training,strict=True)] if checked else []
        self.rows,self.proofs,self.lower=[],[],[]
        for j,(lo,hi) in enumerate(INTERVALS):
            x=np.column_stack([training[k][1][:,:5] for k in (j,j+1)])
            svd=np.linalg.svd(x,full_matrices=False)
            q=svd[0][:,:rank]
            lb=width_bound(x,svd,rank,*leakage[j:j+2]) if checked else F(0)
            self.lower.append(str(lb))
            row=None
            cert=None
            if lb<LIMIT:
                kh,kv=[symmetric(q.T@(m@q)) for m in (h,v)]
                cert=fixed_certificate(h,v,q,kh,kv,lo,hi) if checked else True
                if cert is not None:
                    row=(q,kh,kv)
            self.rows.append(row)
            self.proofs.append(cert)

    def values(self,t):
        row=self.rows[bisect_left(ENDS,t)]
        if row is None:
            return self.direct.values(t)
        q,h,v=row
        u=q@np.linalg.eigh(h+t*v)[1][:,:5]
        return orth_output(u[:,:1],u[:,1:],self.o)


@lru_cache(None)
def hermite_matrix(order):
    powers=range(2*order+2)
    mat=[[comb(i,j)*z**(i-j) if i>=j else 0 for i in powers]
         for z in (-1,1) for j in range(order+1)]
    return np.linalg.inv(mat)


def gauge_jet(y,l):
    # Divide formal series on the right so L^T Y(x) equals the identity.
    g=[l.T@m for m in y]
    if np.linalg.svd(g[0],compute_uv=False)[-1]<1e-5:
        return None
    inv=np.linalg.inv(g[0])
    z=[]
    for j,m in enumerate(y):
        value=m.copy()
        for i in range(j):
            value-=z[i]@g[j-i]
        z.append(value@inv)
    return z


def build_moving(h,v,lo,hi,endpoints,order):
    mid,width=(lo+hi)*.5,(hi-lo)*.5
    assert max(abs(F(t)-F(mid))/F(width) for t in (lo,hi))<=1+PAD
    shift=float(np.rint(np.mean(v.diagonal())))
    hc=h+mid*v
    step=width*(v-shift*np.eye(len(h)))
    left=endpoints[0][1]
    anchor=dict(mid=mid,width=width,u=left,shift=shift)
    slopes=[u.T@(step@u) for _,u in endpoints]
    models=[]
    for sl in CLUSTERS:
        l=left[:,sl]
        jets=[]
        for (d,u),s in zip(endpoints,slopes,strict=True):
            local=graph_model(d,u,s,sl,order)
            if local is None:
                return anchor,None
            jet=gauge_jet(local[0],l)
            if jet is None:
                return anchor,None
            jets.extend(jet)
        y=list(np.einsum('ab,bij->aij',hermite_matrix(order),np.stack(jets)))
        lh,lv=l.T@hc,l.T@step
        b=[lh@y[0]]+[lh@y[i]+lv@y[i-1] for i in range(1,len(y))]+[lv@y[-1]]
        models.append((y,b))
    return anchor,models


class PackedFrames:
    def pack(self):
        self.coefficients=[tuple(np.column_stack(c) for c in zip(m[0][0],m[1][0],strict=True))
                           if proof is not None else None
                           for (_,m),proof in zip(self.rows,self.proofs,strict=True)]

    def values(self,t):
        i=bisect_left(ENDS,t)
        coeff=self.coefficients[i]
        if coeff is None:
            return self.direct.values(t)
        a=self.rows[i][0]
        z=(t-a['mid'])/a['width']
        y=coeff[-1].copy()
        for c in reversed(coeff[:-1]):
            y*=z
            y+=c
        return orth_output(y[:,:1],y[:,1:],self.o)


class Moving(PackedFrames):
    def __init__(self,h,v,o,order=2,checked=True,angles=False):
        self.direct=Lapack(h,v,o,dsyevx)
        self.o=o
        training=nodes(h,v)
        self.rows=[build_moving(h,v,l,r,training[i:i+2],order) for i,(l,r) in enumerate(INTERVALS)]
        self.proofs=[None]*len(self.rows)
        valid=[i for i,(_,m) in enumerate(self.rows) if m is not None]
        if checked and angles:
            from projector_angle_certificate import certify_angles
            self.proofs=certify_angles(h,v,training,self.rows)
        elif valid:
            anchors,models=zip(*(self.rows[i] for i in valid),strict=True)
            proofs=certify(h,v,anchors,models,1+PAD) if checked else [True]*len(valid)
            for i,p in zip(valid,proofs,strict=True):
                self.proofs[i]=p

        self.pack()

