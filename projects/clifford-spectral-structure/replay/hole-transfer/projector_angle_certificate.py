"""Certify moving Hermite frames using endpoint spectral data and low-rank overlaps."""
from fractions import Fraction as F
import numpy as np
from projector_endpoint_batch import Batch,tiled,diagonal,spectrum,inflated_sum
from projector_fast_audit import residual_coefficients
from projector_gap_reuse import PAD,LIMIT
from projector_two_sided import INTERVALS,ENDS,CLUSTERS


def outer_bounds(h,v,training):
    """Prove endpoint Rayleigh bounds on the same test space at both ends."""
    n=len(training)
    times=[INTERVALS[0][0],*ENDS]
    u=Batch(np.stack([q for _,q in training]))
    d=np.array([e for e,_ in training])
    eye=tiled(np.eye(len(h)),n)
    hnode=tiled(h,n).plus(tiled(v,n).times(times))
    orth=u.T().mul(u).plus(eye,-1).upper()
    resid=hnode.mul(u).plus(Batch(u.x*d[:,None,:],
                                    8*np.finfo(float).eps*u.mag*np.abs(d).max(axis=1)),-1).upper()
    assert max(orth)<1
    eigerr=[F(r)/(1-F(o)) for r,o in zip(resid,orth,strict=True)]
    bounds=[[{} for _ in range(2)] for _ in INTERVALS]
    for j in (1,5):
        left=Batch(u.x[:-1,:,:j])
        right=Batch(u.x[1:,:,:j])
        overlap=left.T().mul(right)
        leak=right.plus(left.mul(overlap),-1).upper()
        for i,pair in enumerate(bounds):
            for side,pointing in enumerate((F(0),F(leak[i]))):
                k=i+side
                angle=min(F(1),pointing+F(orth[k]))
                lower=F(d[k,j])-(F(d[k,j])-F(d[k,0]))*angle**2-eigerr[k]
                pair[side][j]=lower
    left0=Batch(u.x[:-1,:,:1])
    for side in range(2):
        hs=Batch(hnode.x[side:side+len(INTERVALS)],hnode.r[side:side+len(INTERVALS)])
        form=left0.T().mul(hs.mul(left0))
        norm=left0.T().mul(left0)
        for i,pair in enumerate(bounds):
            kval=F(form.x[i,0,0])+F(form.r[i])
            den=F(norm.x[i,0,0])+F(norm.r[i])*(1 if kval<0 else -1)
            assert den>0
            pair[side][0]=kval/den
    return bounds


def certify_angles(h,v,training,rows):
    outer=outer_bounds(h,v,training)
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

