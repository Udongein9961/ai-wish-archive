"""Deterministic multinomial risk brackets by three independent quantile coordinates."""
from bisect import bisect_left
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor

import numpy as np
from continuous_profile import Cover, S, BIAS, walsh_interval
from finite_readout import PHI


RANK=65536


def quantiles(n,p,ranks):
    """Outward inverse CDF by unnormalized, integer-enclosed binomial masses."""
    a,b=p.numerator,p.denominator-p.numerator
    mode=(n+1)*a//(a+b)
    scale=10**16
    sides=[]
    for direction in (-1,1):
        k=mode
        lo=hi=scale
        low=[]
        high=[]
        tail=0
        while k>0 if direction<0 else k<n:
            u,v=(k*b,(n-k+1)*a) if direction<0 else ((n-k)*a,(k+1)*b)
            if hi<10**5 and u<v:
                tail=(hi*u+v-u-1)//(v-u)
                break
            lo=lo*u//v
            hi=(hi*u+v-1)//v
            k+=direction
            low.append(lo)
            high.append(hi)
        sides.append((low,high,tail))
    (l,h,lt),(r,s,rt)=sides
    start=mode-len(l)
    from itertools import accumulate
    lower=list(accumulate(l[::-1]+[scale]+r))
    upper=list(accumulate(h[::-1]+[scale]+s,initial=lt))[1:]
    ans=[]
    for rank in ranks:
        assert 0<rank<RANK
        x=(lower[-1]*rank+RANK-1)//RANK
        y=((upper[-1]+rt)*rank+RANK-1)//RANK
        left=0 if x<=lt else min(n,start+bisect_left(upper,x))
        right=bisect_left(lower,y)
        ans.append((left,n if right==len(lower) else start+right))
    return np.array(ans,dtype=np.int64)


def conditional_parameters(mom):
    j,a,b=mom
    parity=[(1+x)/2 for x in j]
    def ratio(sign):
        num=[a[0]+(b[0] if sign==1 else -b[1]),a[1]+(b[1] if sign==1 else -b[0])]
        opts=[F(1,2)+v/(2*(1+sign*x)) for v in num for x in j]
        return min(opts),max(opts)
    return parity,ratio(1),ratio(-1)


class Counts:
    def __init__(self,n,mom,edges,step=32):
        self.n=n
        p,u,v=conditional_parameters(mom)
        ranks=range(1,RANK)
        self.left=quantiles(n,p[0],ranks)[:,0]
        self.right=quantiles(n,p[1],ranks)[:,1]
        self.edges=edges
        self.parts=[]
        for low,high,probs in ((self.left[0],self.right[-1],u),
                               (n-self.right[-1],n-self.left[0],v)):
            nodes=list(range(int(low),int(high),step))+[int(high)]
            ref=round(S*sum(probs)/2)
            # Round the binomial parameters outward to simplify recurrence multipliers.
            pl=F(floor(probs[0]*10**8),10**8)
            ph=F(ceil(probs[1]*10**8),10**8)
            lows=[quantiles(x,pl,edges)[:,0]*S for x in nodes]
            highs=[quantiles(x,ph,edges)[:,1]*S for x in nodes]
            lb=np.min([w-hi*ref for w,hi in zip(lows,nodes[1:])],axis=0)
            ub=np.max([w-lo*ref for w,lo in zip(highs[1:],nodes)],axis=0)
            self.parts.append((ref,lb,ub))

    def target(self,left,right,i,k):
        n=self.n
        kl,kh=int(self.left[left-1]),int(self.right[right-1])
        (u,ul,uh),(v,vl,vh)=self.parts
        # U,V count short-leaf positives within the two parity strata.
        # A=2(U+V)/N-1 and L=2(U-V)/N-J.
        a=[2*(v*n+(u-v)*x)-S*n for x in (kl,kh)]
        b=[(S-2*v)*n+2*(u+v-S)*x for x in (kl,kh)]
        lo=[(2*kl-n)*S,min(a)+2*(ul[i]+vl[k]),min(b)+2*(ul[i]-vh[k+1])]
        hi=[(2*kh-n)*S,max(a)+2*(uh[i+1]+vh[k+1]),max(b)+2*(uh[i+1]-vl[k])]
        return np.array(lo)//n,-((-np.array(hi))//n)


def boundary_anchors(delta,tick,level=8):
    """Subdivide only the one-dimensional outer edges to supply feasible fit points."""
    from math import comb
    from reference_readout import tiles
    from finite_readout import UNIT
    blocks,_=tiles(delta,tick)
    m=ceil(delta*8)
    curves=[]
    for i in range(m):
        curves.append(blocks[i*(i+1)//2,:,:,:,0])
        curves.append(blocks[m*(m-1)//2+i,:,:,-1,:])
    curves=np.stack(curves)
    d=curves.shape[-1]-1
    div=2**d
    left=np.array([[comb(i,j)*2**(d-i) if j<=i else 0 for j in range(d+1)] for i in range(d+1)])
    assert div*(int(abs(curves).max())+level)<2**62
    for _ in range(level):
        curves=np.concatenate([(curves@k.T+div//2)//div for k in (left,left[::-1,::-1])])
    return np.concatenate([curves[...,0],curves[...,-1]])//(UNIT//S)


class SingleTime:
    """Field-cell lower enclosures and feasible corner upper bounds for an entire data box."""
    # Bonus for the positive model, in per-observation KL units scaled by S**2.
    positive_bonus=0
    def __init__(self,cover,extra=None):
        self.cells=[]
        for h in range(2):
            lo,hi,_=np.moveaxis(cover.levels[-1][:,h,0],-1,0)
            anchors=[lv[:,h,0,:,2] for lv in cover.levels]
            if extra is not None:
                anchors.append(extra[:,h])
            corners=np.unique(np.concatenate(anchors),axis=0)
            self.cells.append((lo-BIAS,hi+BIAS,corners))
        self.rad=cover.corner_pad[0]+1  # also covers up to eight rounded edge subdivisions

    def bounds(self,target,h,restrict=None):
        pl,ph=target
        lo,hi,anc=self.cells[h]
        if restrict is not None:
            lo,hi,anc=lo[restrict[0]],hi[restrict[0]],anc[restrict[1]]
        # All bounds in S^2 units. In each coordinate choose an offset at the anchor
        # as a function of the actual observed moment, even when the data box is wide.
        dl=np.maximum(0,np.maximum(pl-hi,lo-ph))
        p0,p1=walsh_interval(pl,ph)
        _,q1=walsh_interval(lo,hi)
        caps=-(-np.maximum(p1,q1)*1024//S)
        lower=np.maximum(dl.max(axis=-1)**2//2,512*(dl**2).sum(axis=1)//caps.max(axis=-1))
        direction=(16*dl//np.maximum(1,dl.max(axis=1,keepdims=True)))*np.sign(pl-hi).clip(-1,1)
        projection=(abs(direction)*dl).sum(axis=1)
        denominator=((caps*(direction@PHI.T)**2).sum(axis=1)+1023)//1024
        assert int(projection.max())<2*10**9
        lower=np.maximum(lower,2*projection**2//np.maximum(1,denominator))
        du=np.maximum(0,np.maximum(ph-anc-BIAS,anc-pl-BIAS))+self.rad
        # The data-dependent candidate differs from the data by at most du coordinatewise.
        base=(p0.min()-du.sum(axis=1))*1024//S
        assert base.min()>0
        upper=(512*(du**2).sum(axis=1)+base-1)//base
        # Sum the four reciprocal denominators in the Walsh basis. When a single
        # moment differs, only the diagonal term contributes.
        bases=(p0-du.sum(axis=1,keepdims=True))*1024//S
        recip=(1024*1024+bases-1)//bases
        diag=recip.sum(axis=1)
        cross=abs(recip@PHI)
        terms=diag*(du**2).sum(axis=1)+2*(cross[:,0]*du[:,1]*du[:,2]+
              cross[:,1]*du[:,0]*du[:,2]+cross[:,2]*du[:,0]*du[:,1])
        # This eight-spin cover is close to uniform; check int64 capacity before using it.
        assert int(du.max())**2*9*int(diag.max())<2**63
        upper=np.minimum(upper,(terms+8191)//8192)
        # On the line joining the data law to the feasible law, 4p_y=1+x_y.
        # Summing 1/(1+x)=1-x+x^2/(1+x) cancels the linear term on the diagonal.
        mag=np.maximum(abs(pl),abs(ph))+du
        denom=S-mag.sum(axis=1)
        assert denom.min()>0
        remainder=((mag**2).sum(axis=1)+denom-1)//denom
        g=1<<14
        diag=g+(g*remainder+S-1)//S
        cross=(g*(mag+remainder[:,None])+S-1)//S
        terms=diag*(du**2).sum(axis=1)+2*(cross[:,0]*du[:,1]*du[:,2]+
              cross[:,1]*du[:,0]*du[:,2]+cross[:,2]*du[:,0]*du[:,1])
        assert int(du.max())**2*9*int(diag.max())<2**63
        upper=np.minimum(upper,(terms+2*g-1)//(2*g))
        return lower,upper

    def restrict(self,target,parent=None):
        result=[]
        for h in range(2):
            outer=parent[h] if parent is not None else None
            lo,up=self.bounds(target,h,outer[:2] if outer else None)
            cap=min(int(up.min()),outer[2]) if outer else int(up.min())
            keep=lo<=cap
            # Discard anchors only as upper-bound proposals. Always retain the best.
            pl,ph=target
            anc=self.cells[h][2] if outer is None else self.cells[h][2][outer[1]]
            dist=np.maximum(0,np.maximum(pl-anc-BIAS,anc-ph-BIAS))
            good=dist.max(axis=1)**2//2<=cap
            good[up.argmin()]=True
            keep=np.flatnonzero(keep)
            good=np.flatnonzero(good)
            result.append((keep if outer is None else outer[0][keep],good if outer is None else outer[1][good],cap))
        return result

    def decide(self,target,keep):
        bounds=[]
        for h in range(2):
            idx=keep[h]
            lo,up=self.bounds(target,h,idx[:2])
            bounds.append((min(int(lo.min()),idx[2]),min(int(up.min()),idx[2])))
        (a,b),(c,d)=bounds
        return 0 if b<c+self.positive_bonus else 1 if d+self.positive_bonus<a else None


class FocusedTime(SingleTime):
    """Keep the whole field domain, subdividing close competitors most finely."""
    def __init__(self,d,tick,depth=8):
        from reference_readout import tiles
        from finite_readout import UNIT
        from math import comb
        parents,rad=tiles(d,tick)
        degree=parents.shape[-1]-1
        div=2**degree
        left=np.array([[comb(i,j)*2**(degree-i) if j<=i else 0 for j in range(degree+1)] for i in range(degree+1)])
        assert div*(int(abs(parents).max())+depth+2)<2**62
        ratio=UNIT//S
        self.rad=(rad+depth+ratio-1)//ratio+1
        outer=boundary_anchors(d,tick,10)
        self.cells=[]
        for h in (0,1):
            leaves=[]
            anchors=[outer[:,h]]
            def visit(net,lv):
                pad=rad+lv
                lo=(net.min(axis=(-2,-1))-pad)//ratio-BIAS
                hi=-((-net.max(axis=(-2,-1))-pad)//ratio)+BIAS
                near=(lo[:,0]<53000)&(hi[:,0]>-25000)&(lo[:,1]<340000)&(hi[:,1]>180000)
                split=near&(lv<depth) if lv>=4 else np.ones(len(net),dtype=bool)
                if np.any(~split):
                    leaves.append((lo[~split],hi[~split]))
                    anchors.append(net[~split,:,0,0]//ratio)
                if np.any(split):
                    kept=net[split]
                    for k in range(0,len(kept),64):
                        children=[]
                        for u in (left,left[::-1,::-1]):
                            side=(u@kept[k:k+64]+div//2)//div
                            for v in (left,left[::-1,::-1]):
                                children.append((side@v.T+div//2)//div)
                        visit(np.concatenate(children),lv+1)
            for parent in parents[:,h]:
                visit(parent[None],0)
            lo=np.concatenate([a for a,b in leaves])
            hi=np.concatenate([b for a,b in leaves])
            # Merge by near-equal nuisance coordinates. The union stays enclosed
            # even if joint means differ. At the decision boundary only the nearest
            # end of the feasible joint-mean interval generally matters.
            groups=np.stack(((lo[:,1]+hi[:,1])//128,(lo[:,2]+hi[:,2])//1024),axis=1)
            _,idx=np.unique(groups,axis=0,return_inverse=True)
            lower=np.full((int(idx.max())+1,3),2*S)
            upper=-lower.copy()
            np.minimum.at(lower,idx,lo)
            np.maximum.at(upper,idx,hi)
            points=np.concatenate(anchors)
            # Keep actual extremal points from each nuisance bin as feasible proposals.
            order=np.lexsort((points[:,0],points[:,2]//512,points[:,1]//64))
            points=points[order]
            keys=points[:,1:]//np.array([64,512])
            jumps=np.flatnonzero(np.any(keys[1:]!=keys[:-1],axis=1))+1
            picked=np.unique(np.r_[0,jumps-1,jumps,len(points)-1])
            self.cells.append((lower,upper,points[picked]))


def integrate(counts,fit,h,tolerance=32):
    edges=counts.edges
    correct=wrong=cells=0
    alltarget=counts.target(1,RANK-1,0,0)
    last=len(edges)-2
    other=[counts.target(1,RANK-1,i,k) for i,k in [(0,last),(last,0),(last,last)]]
    outer=fit.restrict((np.minimum.reduce([alltarget[0]]+[p[0] for p in other]),
                        np.maximum.reduce([alltarget[1]]+[p[1] for p in other])))
    for i,(u0,u1) in enumerate(zip(edges,edges[1:])):
        for k,(v0,v1) in enumerate(zip(edges,edges[1:])):
            area=(u1-u0)*(v1-v0)
            pending=[(1,RANK-1,outer)]
            while pending:
                l,r,keep=pending.pop()
                target=counts.target(l,r,i,k)
                if r-l in (RANK-2,8192,2048,512,127,128):
                    keep=fit.restrict(target,keep)
                label=fit.decide(target,keep)
                cells+=1
                if label is not None:
                    if label==h:
                        correct+=(r-l)*area
                    else:
                        wrong+=(r-l)*area
                elif r-l>tolerance:
                    m=(r+l)//2
                    pending.extend([(l,m,keep),(m,r,keep)])
    den=RANK**3
    return dict(wrongMass=wrong,correctMass=correct,unknownMass=den-wrong-correct,
                denominator=den,boxes=cells,lower=wrong/den,upper=1-correct/den)


@lru_cache(None)
def certified_z(rank,side):
    """A verified normal inverse-CDF bound, expanded by a non-iid Berry--Esseen error."""
    from statistics import NormalDist
    target=F(rank,RANK)+side*F(1,1500)
    if not 0<target<1:
        return None
    z=F((floor if side<0 else ceil)(NormalDist().inv_cdf(float(target))*10000)+side,10000)
    t=abs(z)
    term=total=t
    for j in range(1,48):
        term*=-t*t*F(2*j-1,2*j*(2*j+1))
        total+=term
    extra=term*(-t*t)*F(95,96*97)
    low=F(398942280,10**9)*total
    high=F(398942281,10**9)*(total+extra)
    lo,hi=(F(1,2)+low,F(1,2)+high) if z>=0 else (F(1,2)-high,F(1,2)-low)
    assert hi<target if side<0 else lo>target
    return z


def integrate_short(mom,fit,h,spacing=256,tolerance=8):
    """Integrate over parity and short-leaf counts. Charge the long-leaf tail separately."""
    from finite_readout import binomial_risk
    n=10**6
    p,u,v=conditional_parameters(mom)
    assert min(*u,*v)>=F(46,100) and max(*u,*v)<=F(54,100)
    ranks=range(1,RANK)
    left=quantiles(n,p[0],ranks)[:,0]
    right=quantiles(n,p[1],ranks)[:,1]
    edges=sorted({1,RANK-1,32,RANK-32,128,RANK-128,*range(spacing,RANK,spacing)})
    # Conditional sum of n Bernoulli variables: sd in [498,500] (use a looser 498).
    # E|X-EX|^3 <= .54 Var X, hence BE error <= .5606*.54/498 < 1/1500.
    def resid(rank,side):
        z=certified_z(rank,side)
        if z is None:
            return side*2501*S  # Hoeffding exp(-12.5) < 1/65536
        vals=[z*498,z*500]
        return floor((min(vals)-1)*S) if side<0 else ceil((max(vals)+1)*S)
    zs=[(resid(r,-1),resid(r,1)) for r in edges]
    llo=floor((mom[2][0]-F(42,10000))*S)
    lhi=ceil((mom[2][1]+F(42,10000))*S)
    lp=[(1+x)/2 for x in mom[2]]
    below=ceil(F((S+llo)*n,2*S))
    above=floor(F((S+lhi)*n,2*S))+1
    tail=binomial_risk(n,lp[0],below)[1]+binomial_risk(n,1-lp[1],n-above+1)[1]
    ul,uh=floor(u[0]*S),ceil(u[1]*S)
    vl,vh=floor(v[0]*S),ceil(v[1]*S)
    def target(l,r,i,j):
        kl,kh=int(left[l-1]),int(right[r-1])
        amin=n*vl+min((ul-vl)*kl,(ul-vl)*kh)+zs[i][0]
        amax=n*vh+max((uh-vh)*kl,(uh-vh)*kh)+zs[j][1]
        return np.array([(2*kl-n)*S//n,2*amin//n-S,llo]),np.array([-((n-2*kh)*S//n),-((-2*amax)//n)-S,lhi])
    outer=fit.restrict(target(1,RANK-1,0,len(edges)-1))
    masses=[0,0]
    tested=0
    for i,width in enumerate(np.diff(edges)):
        pending=[(1,RANK-1,outer)]
        while pending:
            l,r,keep=pending.pop()
            box=target(l,r,i,i+1)
            if r-l in (RANK-2,8192,2048,512,128,127):
                keep=fit.restrict(box,keep)
            label=fit.decide(box,keep)
            tested+=1
            if label is not None:
                masses[int(label!=h)]+=(r-l)*int(width)
            elif r-l>tolerance:
                m=(l+r)//2
                pending.extend([(l,m,keep),(m,r,keep)])
    den=RANK**2
    return dict(correctRectangleMass=masses[0],wrongRectangleMass=masses[1],denominator=den,
                longTailUpperPico=ceil(tail*10**12),boxes=tested,
                lowerPico=max(0,floor((F(masses[1],den)-tail)*10**12)),
                upperPico=min(10**12,ceil((1-F(masses[0],den)+tail)*10**12)))
