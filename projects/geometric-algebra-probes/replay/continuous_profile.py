"""Outward bounds on the continuous, bias-profiled multinomial KL for leaf readouts."""
from fractions import Fraction as F
from math import comb, floor, ceil

from finite_readout import PHI, UNIT
from reference_readout import tiles
import numpy as np


S=10**7  # moments in units 1/S, objectives in units 1/S^2
BIAS=S//200


class Cover:
    def __init__(self,delta,ticks,depth=4):
        nets,radii=zip(*(tiles(delta,t) for t in ticks))
        nets=np.stack(nets,axis=2)  # parent, hypothesis, time, moment, x, y
        radius=np.stack(radii)
        degree=nets.shape[-1]-1
        div=2**degree
        left=np.array([[comb(i,j)*2**(degree-i) if j<=i else 0 for j in range(degree+1)]
                       for i in range(degree+1)],dtype=np.int64)
        halves=(left,left[::-1,::-1])
        assert div*(int(abs(nets).max())+depth+1)<2**62
        parts=[[] for _ in range(depth+1)]
        ratio=UNIT//S
        assert ratio*S==UNIT
        for parent in nets:
            sub=parent[None]
            for level,group in enumerate(parts):
                pad=radius+level
                lo=(sub.min(axis=(-1,-2))-pad)//ratio
                hi=-((-sub.max(axis=(-1,-2))-pad)//ratio)
                # Bernstein corner is an actual field point. Retain an enclosure of that point.
                center=sub[...,0,0]//ratio
                group.append(np.stack([lo,hi,center],axis=-1))
                if level<depth:
                    children=[]
                    for u in halves:
                        side=(u@sub+div//2)//div
                        for v in halves:
                            children.append((side@v.T+div//2)//div)
                    sub=np.stack(children,axis=1).reshape(-1,*parent.shape)
        self.levels=[np.concatenate(group) for group in parts]
        self.corner_pad=(radius+depth+ratio-1)//ratio+1


def observed_interval(means):
    return (np.array([[floor(a*S) for a,b in row] for row in means],dtype=np.int64),
            np.array([[ceil(b*S) for a,b in row] for row in means],dtype=np.int64))


def walsh_interval(lo,hi):
    return (S+lo@PHI.clip(min=0).T+hi@PHI.clip(max=0).T,
            S+hi@PHI.clip(min=0).T+lo@PHI.clip(max=0).T)


def cell_bounds(cells,target,rad,shares,joint=True):
    """Pinsker and entropy Hessian bounds, all integer, including the combination of times."""
    plo,phi=target
    lo,hi,anchor=np.moveaxis(cells,-1,0)
    lo,hi=lo-BIAS,hi+BIAS
    diff=np.maximum(0,np.maximum(plo-hi,lo-phi))
    lower=diff.max(axis=-1)**2//2
    p0,p1=walsh_interval(plo,phi)
    q0,q1=walsh_interval(lo,hi)
    dist=np.maximum(0,np.maximum(p0-q1,q0-p1))
    # p0..q1 are four times a probability in units of 1/S.
    cap=-((-np.maximum(p1,q1)*1024)//S)
    assert np.all(cap>0) and int(dist.max())<8*S
    lower=np.maximum(lower,(dist**2*128//cap).sum(axis=-1))
    if joint:
        # Walsh orthogonality: sum_y (p_y-q_y)^2 = sum_j (m_j-m'_j)^2 / 4.
        lower=np.maximum(lower,(512*(diff**2).sum(axis=-1))//cap.max(axis=-1))
    # Evaluate an admissible offset at the lower-left field corner.
    cand=anchor+np.clip((plo+phi)//2-anchor,-BIAS,BIAS)
    q0,q1=walsh_interval(cand-rad,cand+rad)
    base=np.minimum(p0,q0)*1024//S
    assert np.all(base>0), 'positive probability required for this upper bound'
    dist=np.maximum(p1-q0,q1-p0)
    assert int(dist.max())<8*S
    upper=((dist**2*128+base-1)//base).sum(axis=-1)
    def combine(v,up):
        result=sum((c*v[:,j].astype(object) for j,c in enumerate(shares)))
        den=sum(shares)
        return np.asarray((result+(den-1 if up else 0))//den,dtype=np.int64)
    return combine(lower,False),combine(upper,True)


def tangent(cells,target,rad,shares):
    """A KL dual witness per cell, with rational verification of a floating proposal."""
    plo,phi=target
    p0,p1=walsh_interval(plo,phi)
    pm=(p0+p1)/(8*S)
    lo,hi,anchor=np.moveaxis(cells,-1,0)
    def fit(low,high):
        m=np.clip((plo+phi)/(2*S),low,high)
        for _ in range(6):
            for j,sign in enumerate(PHI.T):
                v=1+m@PHI.T
                step=(pm*sign/v).sum(axis=-1)/(pm/v**2).sum(axis=-1)
                m[...,j]=np.clip(m[...,j]+step,low[...,j],high[...,j])
        return m
    q=fit((lo-BIAS)/S,(hi+BIAS)/S)
    unit=2**20
    x=np.rint(unit*np.clip(4*pm/(1+q@PHI.T)-1,-.25,.25)).astype(np.int64)
    corner=fit((anchor-BIAS)/S,(anchor+BIAS)/S)
    q0,q1=walsh_interval(anchor+np.clip(np.rint(corner*S).astype(np.int64)-anchor,-BIAS,BIAS)-rad,
                         anchor+np.clip(np.rint(corner*S).astype(np.int64)-anchor,-BIAS,BIAS)+rad)
    lows=[]
    highs=[]
    for i in range(len(cells)):
        a=b=F(0)
        for j,n in enumerate(shares):
            # D >= E_p log(1+x) - E_q x; bound log(1+x) >= x-x^2/[2(1-|x|)^2].
            # In E_(p-q) x the constant Walsh coefficient cancels.
            v=x[i,j]
            coeff=v@PHI
            lowdiff=plo[j]-hi[i,j]-BIAS
            highdiff=phi[j]-lo[i,j]+BIAS
            gain=F(sum(int(c)*int(d) for c,d in zip(coeff,np.where(coeff>=0,lowdiff,highdiff))),4*S*unit)
            loss=sum(F(int(p)*int(z)**2,8*S*(unit-abs(int(z)))**2) for p,z in zip(p1[j],v))
            a+=n*(gain-loss)
            for pmin,pmax,qmin,qmax in zip(p0[j],p1[j],q0[i,j],q1[i,j]):
                den=min(int(pmin),int(qmin))
                assert den>0
                diff=max(int(pmax-qmin),int(qmax-pmin))
                b+=n*F(diff**2,8*S*den)
        lows.append(floor(a*S*S/sum(shares)))
        highs.append(ceil(b*S*S/sum(shares)))
    return np.array(lows),np.array(highs)


def classify(cover,target,shares,joint=True,polish=True):
    active=[np.arange(len(cover.levels[0])) for _ in range(2)]
    best=[2**62]*2
    lower=[0,0]
    examined=0
    for depth,level in enumerate(cover.levels):
        for h in range(2):
            ids=active[h]
            if not len(ids):
                continue
            a,b=cell_bounds(level[ids,h],target,cover.corner_pad,shares,joint)
            examined+=len(ids)
            best[h]=min(best[h],int(b.min()))
            # Discarded parents had lower bound above their class incumbent at that level.
            lower[h]=max(lower[h],min(best[h],int(a.min())))
            assert lower[h]<=best[h]
            active[h]=(4*ids[a<=best[h],None]+np.arange(4)).ravel()
        label=0 if best[0]<lower[1] else 1 if best[1]<lower[0] else None
        if label is not None:
            break
    before=label
    refined=0
    if polish and label is None:
        for h in range(2):
            ids=active[h][::4]//4
            if len(ids):
                a,b=tangent(level[ids,h],target,cover.corner_pad,shares)
                refined+=len(ids)
                best[h]=min(best[h],int(b.min()))
                lower[h]=max(lower[h],min(best[h],int(a.min())))
                assert lower[h]<=best[h]
        label=0 if best[0]<lower[1] else 1 if best[1]<lower[0] else None
    return dict(label=label,beforeTangent=before,tangentCells=refined,depth=depth,examined=examined,
                KLInterval=[[lower[h],best[h]] for h in (0,1)])
