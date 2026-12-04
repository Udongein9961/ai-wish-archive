"""Field-uniform risk bounds for a threshold selected from the same late records."""
from fractions import Fraction as F
from math import ceil, comb, floor

import numpy as np
from finite_readout import UNIT, normal_tail_up, risk_certificate, root_down
from offset_limits import exp_minus_upper
from reference_readout import tiles
from reference_experiment import point_box
from time_risk import cdf, D


B=UNIT//200
N=10**6
DELTA=F('.86835')


def split_ranges(net,pad,depth):
    """Ranges in each field subcell, splitting the x and y Bernstein nets."""
    degree=net.shape[-1]-1
    den=2**degree
    left=np.array([[comb(i,j)*2**(degree-i) if j<=i else 0
                    for j in range(degree+1)] for i in range(degree+1)])
    assert den*(int(abs(net).max())+depth+1)<2**62
    for _ in range(depth):
        children=[]
        for u in (left,left[::-1,::-1]):
            side=(u@net+den//2)//den
            for v in (left,left[::-1,::-1]):
                children.append((side@v.T+den//2)//den)
        net=np.concatenate(children)
    return net.min(axis=(-2,-1))-pad-depth,net.max(axis=(-2,-1))+pad+depth


def prepare(w,depth=3):
    m,n=w.denominator,w.numerator
    late,lp=tiles(DELTA,72)
    early,ep=tiles(DELTA,54)
    common=m*late[:,:,0]+n*(late[:,:,1]-early[:,:,1])
    lo,hi=split_ranges(common,m*lp[0]+n*(lp[1]+ep[1]),depth)
    al,ah=split_ranges(late[:,:,1],lp[1],depth)
    rule=risk_certificate(DELTA,N,54,w,-w)
    return lo,hi,al,ah,rule


def design(w,prepared,drift,band,width):
    m,n=w.denominator,w.numerator
    norm=m+2*n
    lo,hi,al,ah,rule=prepared
    # The Horvitz-Thompson estimate of the late short mean lies in [-2,2].
    edges=[-2*UNIT,*range(0,UNIT//5,width),2*UNIT] if width else [-2*UNIT,2*UNIT]
    margins=[]
    limits=[]
    for l,r in zip(edges,edges[1:]):
        bl=np.maximum(-B,l-band-ah)
        bh=np.minimum(B,r+band-al)
        valid=bl<=bh
        # Adversarial late and early short biases share the drift constraint.
        pos=(int((lo[:,0]-m*B+n*np.maximum(-drift,bl[:,0]-B))[valid[:,0]].min())
             if valid[:,0].any() else 4*norm*UNIT)
        neg=(int((hi[:,1]+m*B+n*np.minimum(drift,bh[:,1]+B))[valid[:,1]].max())
             if valid[:,1].any() else -4*norm*UNIT)
        limits.append((neg,pos))
        cut=(pos+neg)//(2*norm)
        margins.append(min(pos-norm*cut,norm*cut-neg))
    smallest=min(margins)
    margin=F(smallest,norm*UNIT)
    # Merge adjacent bins exactly when one cutoff can preserve the certified margin.
    short_edges=[edges[0]]
    cuts=[]
    lower,upper=-4*UNIT,4*UNIT
    for i,(neg,pos) in enumerate(limits):
        l=-((-(neg+smallest))//norm)
        r=(pos-smallest)//norm
        if max(l,lower)>min(r,upper):
            cuts.append((lower+upper)//2)
            short_edges.append(edges[i])
            lower,upper=l,r
        else:
            lower,upper=max(lower,l),min(upper,r)
    cuts.append((lower+upper)//2)
    short_edges.append(edges[-1])
    for i,(neg,pos) in enumerate(limits):
        j=sum(e<=edges[i] for e in short_edges[1:-1])
        assert neg+smallest<=norm*cuts[j]<=pos-smallest
    # The scalar score is fixed for every bin. For each true law, every bin
    # reachable on the good event has a threshold at least 'margin' from its mean.
    late_probability=F(m+n,norm)
    miss=2*exp_minus_upper(N*(F(band,UNIT)*late_probability)**2/2) if width else F(0)
    tails=[]
    for h,(vl,vh) in enumerate(rule['varianceIntervalsPico']):
        a,b=rule['nominalMeanIntervalsPico'][h]
        max_mean=F(max(abs(a),abs(b)),UNIT)+F(B,UNIT)
        be=F(48,100)*(1+max_mean)/root_down(F(N*vl,UNIT))
        tail=F(1)
        if margin>0:
            z=root_down(N*margin**2/F(vh,UNIT))
            tail=min(F(1),miss+normal_tail_up(z)+be)
        tails.append(ceil(UNIT*tail))
    return dict(marginPico=floor(UNIT*margin),riskUpperPico=tails,
                binMissUpperPico=ceil(UNIT*miss),edgesPico=short_edges,cutsPico=cuts)


def boundary(w,prepared,band,width):
    lo,hi=0,10001
    while hi-lo>1:
        mid=(lo+hi)//2
        result=design(w,prepared,mid*10**6,band,width)
        if max(result['riskUpperPico'])<=UNIT//20:
            lo=mid
        else:
            hi=mid
    result=design(w,prepared,lo*10**6,band,width)
    return lo,result


def fixed_cut_obstruction(drift=F('.008')):
    """Uniform in w>=0 and in the constant cutoff for the matched iid score design."""
    bounds=[]
    sd=F('.995')
    for h,fields in [(0,(DELTA,F(0))),(1,(DELTA,DELTA)),(1,(F(0),F(0)))]:
        direction=2*h-1
        early=point_box(fields,h,54)[1]
        late=point_box(fields,h,72)
        def interval(box,bias):
            a,e=box
            return a+bias-e,a+bias+e
        j=interval(late[0],direction*F('.005'))
        a=interval(late[1],direction*drift/2)
        l=interval(late[2],F(0))
        e=interval(early,-direction*drift/2)
        vj,va,ve=[1-max(map(abs,z))**2 for z in (j,a,e)]
        cov=l[0]-max(x*y for x in j for y in a)
        # Within-time variances lower bound the full routed-score variance.
        assert min(vj-sd**2,2*vj+2*cov+ve-3*sd**2,
                   2*(2*cov+ve)+va+ve-3*sd**2,2*(va+ve)-sd**2)>0
        bounds.append((j,(a[0]-e[1],a[1]-e[0])))
    lines=[(bounds[0][0][1]-j[0],bounds[0][1][1]-d[0]) for j,d in bounds[1:]]
    (a,b),(c,d)=lines
    end=F(1,20)
    cross=(c-a)/(b-d)
    assert 0<cross<end and d<0 and c+d*end<0
    z=max(1000*min(a+b*w,c+d*w)/(2*sd*(1+w)) for w in (0,cross,end))
    # Each signed score lies in [-1,1], so its third moment is <= 2 Var.
    be=F(48,100)*2*(1+2*end)/(1000*sd*(1+end))
    lower=cdf(-ceil(z*D))[0]-ceil(UNIT*be)
    reversed_lower=UNIT//2-ceil(UNIT*F(48,100)*4/(1000*sd))
    return dict(drift=str(drift),maxZUpperPico=ceil(UNIT*z),crossoverWeight=str(cross),
                riskLowerPico=min(lower,reversed_lower))


def predict(counts,w,rule):
    """Return a plus decision for counts [early -, early +, late --, -+, +-, ++]."""
    from finite_readout import PHI
    counts=np.asarray(counts)
    if not np.issubdtype(counts.dtype,np.integer) or counts.shape[-1]!=6:
        raise ValueError('six integer counts required')
    if np.any(counts<0) or np.any(counts>N) or np.any(counts.sum(axis=-1)!=N):
        raise ValueError('expected one million resets')
    m,n=w.denominator,w.numerator
    late_short=counts[...,2:]@PHI[:,1]
    edges=[ceil(F(e*N*(m+n),UNIT*(m+2*n))) for e in rule['edgesPico'][1:-1]]
    bins=np.searchsorted(edges,late_short,side='right')
    cuts=np.array([ceil(F(c*N*(m+n),UNIT)) for c in rule['cutsPico']])
    total=m*(counts[...,2:]@PHI[:,0])+n*late_short+(m+n)*(counts[...,0]-counts[...,1])
    return total>=cuts[bins]
