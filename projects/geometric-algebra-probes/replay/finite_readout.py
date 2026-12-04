"""Finite-budget risk certificates for passive two-leaf readout."""
from fractions import Fraction as F
from math import ceil, floor, isqrt

from leakage_box import DEG_T, HT, T, factor, raw_node, time_moment, weights
from reference_readout import ATT, BOUND, UNIT, tiles
import numpy as np


# Outcome order (--), (-+), (+-), (++), with columns ab,a,b.
PHI=np.array([[1,-1,-1],[-1,-1,1],[-1,1,-1],[1,1,1]],dtype=np.int64)
LAST=int(T/HT)


def binomial_risk(n,p,cut,tie=F(0)):
    """Outward interval for Pr[K<cut]+tie*Pr[K=cut], no floating point or large factorials."""
    if not (n>=1 and 0<p<1 and 0<=tie<=1):
        raise ValueError('invalid binomial experiment')
    scale=10**32
    x,y=p.numerator,p.denominator-p.numerator
    mode=(n+1)*x//(x+y)
    def weight(k):
        return tie.denominator if k<cut else tie.numerator if k==cut else 0
    denom_lo=denom_hi=scale
    num_lo=num_hi=scale*weight(mode)
    for step in (-1,1):
        k=mode
        lo=hi=scale
        while (k>0 if step==-1 else k<n):
            a,b=(k*y,(n-k+1)*x) if step==-1 else ((n-k)*x,(k+1)*y)
            assert a<=b
            if hi<10**12 and a<b:
                # Subsequent consecutive-mass ratios only decrease on this side of the mode.
                tail=(hi*a+b-a-1)//(b-a)
                denom_hi+=tail
                num_hi+=tail*tie.denominator
                break
            k+=step
            lo=lo*a//b
            hi=(hi*a+b-1)//b
            denom_lo+=lo
            denom_hi+=hi
            num_lo+=lo*weight(k)
            num_hi+=hi*weight(k)
    return F(num_lo,denom_hi*tie.denominator),min(F(1),F(num_hi,denom_lo*tie.denominator))


def time_nets(fields,h):
    trace,err,edges,g,masks=raw_node(*fields,'both',False)
    off,mat,den,leb=weights(DEG_T)
    nodes=np.array([[abs(i+j) for j in off] for i in range(LAST)])
    centers=[]
    pads=[]
    for j,(mask,a) in enumerate(zip(masks,ATT)):
        data=trace[h,:,j][nodes].astype(object)@mat.T
        divisor=den*a.denominator
        centers.append(((data*a.numerator+divisor//2)//divisor).astype(np.int64))
        pads.append(ceil(UNIT*a*(err*leb+factor(DEG_T,HT)*time_moment(edges,g,mask)))+1)
    return np.stack(centers,axis=1),np.array(pads,dtype=np.int64)


def trace_bounds(plus,minus,levels):
    """Cellwise intervals for twice the midpoint m and twice the half-difference d, in trillionths."""
    p,radp=time_nets(plus,0)
    q,radq=time_nets(minus,1)
    blocks=np.stack((p+q,p-q),axis=1)
    from math import comb
    degree=blocks.shape[-1]-1
    div=2**degree
    left=np.array([[comb(i,j)*2**(degree-i) if j<=i else 0 for j in range(degree+1)] for i in range(degree+1)])
    assert div*(int(np.max(abs(blocks)))+levels)<2**62
    for _ in range(levels):
        blocks=np.stack([(blocks@w.T+div//2)//div for w in (left,left[::-1,::-1])],axis=1)
        blocks=blocks.reshape(-1,2,3,degree+1)
    pad=radp+radq+levels
    return blocks.min(axis=-1)-pad,blocks.max(axis=-1)+pad


def dominating_coin(plus,minus,levels=3,parity_only=False):
    """Construct a binary experiment that simulates any time query for a fixed admissible pair."""
    lo,hi=trace_bounds(plus,minus,levels)
    bound=F(0)
    worst=0
    audit={int(k):np.zeros(1 if parity_only else 3) for k in np.linspace(0,len(lo)-1,33,dtype=int)}
    for i in range(len(lo)):
        # m is the true class midpoint. Use a common half-difference u throughout this time cell.
        lower=[F(int(v),2*UNIT)-BOUND for v in hi[i,1]]
        upper=[F(int(v),2*UNIT)+BOUND for v in lo[i,1]]
        assert all(x<=y for x,y in zip(lower,upper))
        def project(k,v):
            return max(lower[k],min(upper[k],v))
        raw=[project(k,F(0)) for k in range(3)]
        if parity_only:
            # Only two outcomes. Both conditional likelihood ratios depend on the joint mean alone.
            pmin=1-F(max(abs(int(lo[i,0,0])),abs(int(hi[i,0,0]))),2*UNIT)
            assert pmin>0
            eps=abs(raw[0])/pmin
            if i in audit:
                audit[i]=np.array([float(raw[0])])
            if eps>bound:
                bound,worst=eps,i
            continue
        if not any(raw):
            continue
        m=[F(int(x)+int(y),4*UNIT) for x,y in zip(lo[i,0],hi[i,0])]
        # Try tilting on each bit, which equalizes the likelihood ratios within its two strata.
        options=[raw]
        for j in range(3):
            u=raw.copy()
            for k in range(3):
                if k!=j:
                    u[k]=project(k,u[j]*(m[3-j-k]-m[k]*m[j])/(1-m[j]**2))
            options.append(u)
        probs=[1+F(sum(int(s)*(int(lo[i,0,k]) if s>0 else int(hi[i,0,k])) for k,s in enumerate(row)),2*UNIT)
               for row in PHI]
        assert min(probs)>0
        ratios=[max(abs(sum(int(s)*v for s,v in zip(row,u)))/p for row,p in zip(PHI,probs)) for u in options]
        eps=min(ratios)
        if i in audit:
            audit[i]=np.array(list(map(float,options[ratios.index(eps)])))
        if eps>bound:
            bound,worst=eps,i
    assert 0<=bound<1
    from reference_experiment import full_means
    t=np.array([(i+.5)*float(T)/len(lo) for i in audit])
    p=full_means(plus,t)[0]
    q=full_means(minus,t)[1]
    chars=np.array([[-1],[1]]) if parity_only else PHI
    for k,(i,u) in enumerate(audit.items()):
        mid=(p[k]+q[k])[:len(u)]/2
        difference=(p[k]-q[k])[:len(u)]/2
        assert np.max(abs(u-difference))<=float(BOUND)+1e-12
        r=(1+chars@mid)/len(chars)
        change=(chars@u)/len(chars)
        if bound:
            first=r+change/float(bound)
            second=r-change/float(bound)
            assert min(first.min(),second.min())>=-1e-12
            for s in (-1,1):
                rec=((1+s*float(bound))*first+(1-s*float(bound))*second)/2
                assert np.max(abs(rec-(r+s*change)))<1e-12
    return dict(plus=list(map(str,plus)),minus=list(map(str,minus)),timeCells=len(lo),
                worstCell=worst,coinMeanUpperPico=ceil(bound*UNIT),spectralAuditTimes=len(audit))


def root_down(x):
    return F(isqrt(x.numerator*UNIT**2//x.denominator),UNIT)


def normal_tail_up(x):
    # Lower alternating partial sum for the integral of exp(-t^2/2) on [0,x].
    x=min(F(3),max(F(0),x))
    term=total=x
    for j in range(1,26):
        term*=-x*x*F(2*j-1,2*j*(2*j+1))
        total+=term
    return F(1,2)-F(39894228,10**8)*total


def coeff_interval(blocks,pad,coeff):
    den=1
    from math import lcm
    for c in coeff:
        den=lcm(den,c.denominator)
    mult=[int(c*den) for c in coeff]
    # Quantize the final coefficient form if its exact denominator exceeds int64.
    scale=10**6
    ints=[round(c*scale) for c in coeff]
    error=sum(abs(c-F(v,scale)) for c,v in zip(coeff,ints))
    if sum(abs(v) for v in mult)*int(abs(blocks).max())<2**62:
        scale,ints,error=den,mult,F(0)
    assert sum(abs(v) for v in ints)*int(abs(blocks).max())<2**62
    center=sum(v*blocks[:,:,k] for k,v in enumerate(ints))
    radius=F(sum(abs(v)*int(r) for v,r in zip(ints,pad)),scale*UNIT)+error
    # The error term multiplies a true attenuated mean, bounded by one.
    return center,scale,radius


def combined(delta,forms):
    # Same cell and Bernstein basis for all read times. Add before bounding extrema.
    total=0
    radius=F(0)
    for tick,coeff in forms:
        blocks,pad=tiles(delta,tick)
        center,den,r=coeff_interval(blocks,pad,coeff)
        total=total+(center+den//2)//den
        radius+=r+F(1,UNIT)
    return [(F(int(total[:,h].min()),UNIT)-radius,F(int(total[:,h].max()),UNIT)+radius) for h in (0,1)]


def risk_certificate(d,n,k,w,z,l=F(0),band=F(0)):
    """Randomize duration iid, then average the actual observed categorical score."""
    if k==LAST and z:
        w,z=w+z,F(0)
    late_norm=1+abs(w)+abs(l)
    norm=late_norm+abs(z)
    f=abs(z)/norm
    zero=F(0)
    forms=[(LAST,(1/norm,w/norm,l/norm))]
    if z:
        forms.append((k,(zero,z/norm,zero)))
    bounds=combined(d,forms)
    mid=round(UNIT*(bounds[0][0]+bounds[1][1])/2)
    cut=F(mid,UNIT)
    m=min(bounds[0][0]-cut,cut-bounds[1][1])-BOUND
    # The early score is a sign. The square of the late score has a three-moment expansion.
    c=(1-f)/late_norm**2
    second=combined(d,[(LAST,(2*w*l*c,2*l*c,2*w*c))])
    base=f+c*(1+w*w+l*l)
    uncertainty=2*c*(abs(w*l)+abs(w)+abs(l))*BOUND
    tail=[]
    variances=[]
    for (lb,ub),(low,high) in zip(bounds,second):
        vhi=min(F(1),base+high+uncertainty-max(0,lb-BOUND,-ub-BOUND)**2)
        maxmean=max(abs(lb),abs(ub))+BOUND
        vlo=base+low-uncertainty-maxmean**2
        assert vlo>0
        variances.append([floor(vlo*UNIT),ceil(vhi*UNIT)])
        if m<=band:
            tail.append(UNIT)
        else:
            score=root_down(n*(m-band)**2/vhi)
            # |X-mu| <= 1+|mu| gives a third absolute central moment <= (1+|mu|) variance.
            tail.append(ceil(UNIT*(normal_tail_up(score)+F(48,100)*(1+maxmean)/root_down(n*vlo))))
    row=dict(delta=str(d),budget=n,earlyTick=k,conditionalEarlyProbability=str(f),lateShort=str(w),
             earlyShort=str(z),lateLong=str(l),thresholdPico=mid,marginPico=floor(m*UNIT),
             nominalMeanIntervalsPico=[[floor(x*UNIT),ceil(y*UNIT)] for x,y in bounds],
             varianceIntervalsPico=variances,
             overrideBandPico=floor(band*UNIT),categoricalErrorUpperPico=tail)
    # Independent randomized rounding of the score to a sign gives an exact binomial baseline.
    threshold=ceil(n*(1+cut)/2)
    p=(1+bounds[0][0]-BOUND)/2
    q=(1+bounds[1][1]+BOUND)/2
    tails=[binomial_risk(n,p,threshold)[1],binomial_risk(n,1-q,n-threshold+1)[1]]
    return dict(row,routedErrorUpperPico=[ceil(UNIT*a) for a in tails])
