"""Lazy fallback experiments on the frozen H8 parent mesh."""
from bisect import bisect_left
from fractions import Fraction as F
import numpy as np
from scipy.linalg.lapack import dsyevx
from projector_angle_certificate import outer_bounds
from projector_endpoint_batch import Batch,tiled,spectrum,inflated_sum
from projector_fast_audit import residual_coefficients,up
from projector_gap_reuse import PAD,LIMIT,mesh
from projector_interior_ritz import Interior
from projector_origin_bench import Lapack
from projector_two_sided import INTERVALS,ENDS,SPAN,CLUSTERS,nodes,build_moving,PackedFrames,symmetric

def frozen_caps(h,v,rows,outer):
    """Version of the archived power-basis proof taking reusable endpoint enclosures."""
    valid=[i for i,(_,m) in enumerate(rows) if m is not None]
    certificates=[None]*len(rows)
    if not valid:
        return certificates
    anchors,models=zip(*(rows[i] for i in valid),strict=True)
    count=len(valid)
    mids,widths,shifts=(np.array([a[k] for a in anchors]) for k in ('mid','width','shift'))
    eye=tiled(np.eye(len(h)),count)
    vel=tiled(v,count)
    hc=tiled(h,count).plus(vel.times(mids))
    step=vel.plus(eye.times(shifts),-1).times(widths)
    vnorm=F(Batch(v[None,:,:]).upper()[0])
    radius=1+PAD
    caps=[[] for _ in valid]
    for band,sl in enumerate(CLUSTERS):
        ys,bs=[[Batch(np.stack(t)) for t in zip(*(m[band][p] for m in models),strict=True)] for p in (0,1)]
        rem=residual_coefficients(hc,step,ys,bs,Batch(np.zeros_like(ys[0].x)),Batch.mul,Batch.plus,
                                  lambda a,b:a.plus(b,-1))
        rn=np.stack([r.upper() for r in rem],axis=1)
        yn=np.stack([y.upper() for y in ys[1:]],axis=1)
        bn=np.stack([b.upper() for b in bs[2:]],axis=1)
        orth=ys[0].T().mul(ys[0]).plus(tiled(np.eye(sl.stop-sl.start),count),-1).upper()
        gaps=[[] for _ in valid]
        for side,z in enumerate((-radius,radius)):
            line=bs[0].plus(bs[1].times(float(z)))
            sym=Batch((line.x+line.x.swapaxes(1,2))*.5)
            d,e=spectrum(sym)
            skew=line.plus(sym,-1).upper()
            for k,i in enumerate(valid):
                dx=z*F(widths[k])
                drift=abs(F(mids[k])+dx-F(INTERVALS[i][side]))*vnorm
                offset=dx*F(shifts[k])
                out=outer[i][side]
                gap=out[sl.stop]-offset-F(d[k,-1])
                if sl.start:
                    gap=min(gap,F(d[k,0])-(out[0]-offset))
                gaps[k].append(gap-drift-e[k]-F(skew[k]))
        for k in range(count):
            floor=1-F(orth[k])-radius*inflated_sum(yn[k],radius)
            gap=min(gaps[k])-radius**2*inflated_sum(bn[k],radius)
            cap=inflated_sum(rn[k],radius)/(gap*floor) if min(floor,gap)>0 else F(1)
            caps[k].append(cap)
    for i,(a,b) in zip(valid,caps,strict=True):
        if 2*a+b<LIMIT:
            certificates[i]=dict(bounds=list(map(str,(a,b,2*a+b))))
    return certificates


class LazyInterior(Interior):
    """Use the original per-query test and train three internal snapshots upon first access."""
    def __init__(self,h,v,o,direct,training,outer):
        self.h,self.v,self.o,self.direct=h,v,o,direct
        self.eye=np.eye(5)
        self.mag=up(np.linalg.norm(h)+SPAN*np.linalg.norm(v))
        self.training,self.outer=training,outer
        self.rows=[None]*len(INTERVALS)
        self.used=False
        self.last=None

    def train(self,i):
        l,r=INTERVALS[i]
        samples=[self.training[i][1][:,:5]]
        for _,t in list(mesh(l,r,2))[:-1]:
            _,u,m,_,info=dsyevx((self.h+t*self.v).T,range=b'I',il=1,iu=5,lower=1,
                                 overwrite_a=1,**self.direct.options)
            assert m==5 and info==0
            samples.append(u)
        samples.append(self.training[i+1][1][:,:5])
        q=np.linalg.svd(np.column_stack(samples),full_matrices=False)[0]
        assert q.shape==(64,25)
        lr=np.array([[float(b[j]) for j in (0,1,5)] for b in self.outer[i]])
        pad=(1+np.max(abs(lr)))*2**-38
        self.rows[i]=(q,symmetric(q.T@(self.h@q)),symmetric(q.T@(self.v@q)),lr,pad)


class Routed(PackedFrames):
    def __init__(self,h,v,o,policy):
        self.direct=Lapack(h,v,o,dsyevx)
        self.o,self.policy=o,policy
        training=nodes(h,v)
        self.rows=[build_moving(h,v,l,r,training[i:i+2],3) for i,(l,r) in enumerate(INTERVALS)]
        outer=outer_bounds(h,v,training)
        self.proofs=frozen_caps(h,v,self.rows,outer)
        self.pack()
        self.pod=LazyInterior(h,v,o,self.direct,training,outer) if policy=='lazy25' else None
        self.route='direct'

    def values(self,t):
        i=bisect_left(ENDS,t)
        if self.coefficients[i] is not None:
            self.route='moving'
            return super().values(t)
        if self.pod is None:
            self.route='direct'
            return self.direct.values(t)
        if self.pod.rows[i] is None:
            self.pod.train(i)
        out=self.pod.values(t)
        self.route='snapshot' if self.pod.used else 'direct'
        return out

