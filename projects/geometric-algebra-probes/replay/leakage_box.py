"""Continuous parameter and time coverage for the two-static-leaf six-site ring."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, comb, factorial, floor, lcm, prod

from residual_experiment import T,arc,model
from residual_arc import ALPHA,UNIT
from local_field_certificate import conditional_gap
from quartic_leakage import SINGLE
import numpy as np


SIX=(arc(2,1),arc(4,2))
HT=F(1,32)
DEG_T=7


@lru_cache(None)
def weights(degree,fraction=F(1)):
    """Bernstein controls of each cardinal polynomial on the requested part of one cell."""
    offsets=tuple(range(-degree//2+1,degree//2+2))
    if degree%2!=1 or not 0<fraction<=1 or len(offsets)!=degree+1:
        raise ValueError('need an odd degree and a fraction of a cell in (0,1]')
    columns=[]
    for i in offsets:
        poly=[F(1)]
        den=1
        for j in offsets:
            if i!=j:
                poly=[fraction*a-j*b for a,b in zip([0]+poly,poly+[0])]
                den*=i-j
        columns.append([sum(poly[j]*F(comb(k,j),comb(degree,j)) for j in range(k+1))/den
                        for k in range(degree+1)])
    mat=np.array(columns,dtype=object).T
    common=lcm(*(w.denominator for row in mat for w in row))
    integers=np.array([[int(w*common) for w in row] for row in mat],dtype=object)
    assert all(sum(row)==common for row in integers)
    return offsets,integers,common,F(max(sum(map(abs,row)) for row in integers),common)


def factor(degree,step):
    # On a central cell each symmetric pair of node distances is maximal at its centre.
    return step**(degree+1)*prod(F(2*k+1,2)**2 for k in range((degree+1)//2))/factorial(degree+1)


@lru_cache(None)
def time_moment(edges,fields,mask):
    """Sum of exact eighth frequency moments of the two flux hypotheses."""
    total=F(0)
    for sign in (1,-1):
        terms=[((1<<a)|(1<<b),0,F(v)*(sign if j==0 else 1))
               for j,(a,b,v) in enumerate(edges) if v]
        terms.extend((0,1<<i,F(g)) for i,g in enumerate(fields) if g)
        state={(0,mask):F(1)}
        for _ in range(4):
            following={}
            for (z,x),amp in state.items():
                for u,v,w in terms:
                    diff=(v&z).bit_count()%2-(u&x).bit_count()%2
                    if diff:
                        key=z^u,x^v
                        following[key]=following.get(key,0)+2*diff*w*amp
            state={key:w for key,w in following.items() if w}
        total+=sum(v*v for v in state.values())
    return total


@lru_cache(None)
def raw_node(e0,e1,switch,quick):
    """Complete model time samples before taking differences or time-window bounds."""
    n,edges,g,p=model(SIX,e0,e1,switch)
    probes=[p,1<<(n-2),1<<(n-1)] if switch=='both' else [p]
    count=int(T/HT)+DEG_T//2
    samples,err,_=conditional_gap(n,edges,g,[i for i,w in enumerate(g) if w],HT*count,count,
                                  probes,quick,return_models=True)
    return samples,err,tuple(edges),tuple(g),probes


@lru_cache(None)
def node(e0,e1,switch,quick):
    """Joint means at T and rigorous continuous-window controls; raw trillionths."""
    # SIX has both roots centered. Reversing both arcs exchanges endpoints.
    # Move the flipped edge back by a spin-X sign gauge; all X probes are invariant.
    if e0<e1:
        return node(e1,e0,switch,quick)
    samples,err,edges,g,probes=raw_node(e0,e1,switch,quick)
    at=int(T/HT)
    means=[int(samples[i,at,0]) for i in range(2)] if switch=='both' else []
    off,mat,den,leb=weights(DEG_T)
    caps=[]
    for j,mask in enumerate(probes):
        if switch=='both' and j==0:
            continue
        y=samples[0,:,j]-samples[1,:,j]
        # The real self-correlation is an even function of time.
        blocks=np.array([[int(y[abs(k+s)]) for s in off] for k in range(at)],dtype=object)
        control=max(abs(blocks@mat.T).ravel())
        pad=factor(DEG_T,HT)*time_moment(tuple(edges),tuple(g),mask)
        caps.append(ceil(F(control,den)+UNIT*(2*leb*err+pad)))
    return means,ceil(UNIT*err),caps


def field_cells(delta,step,degree):
    if delta<=0 or step<=0:
        raise ValueError('the interpolation cover requires a positive box radius and grid step')
    offsets,_,_,leb=weights(degree)
    nodes=ceil(delta/step)
    blocks=[]
    for i in range(nodes):
        _,w,den,_=weights(degree,min(F(1),delta/step-i))
        blocks.append(([abs(i+s) for s in offsets],w,den))
    indices=sorted({j for ix,_,_ in blocks for j in ix})
    return blocks,indices,leb


def extrema(blocks,data):
    """Minimum and maximum Bernstein coefficients, using exchange symmetry of the fields."""
    low=high=None
    for i,(x,w,d) in enumerate(blocks):
        for y,v,b in blocks[:i+1]:
            tile=w@data[np.ix_(x,y)]@v.T
            lo,hi=F(min(tile.ravel()),d*b),F(max(tile.ravel()),d*b)
            low=lo if low is None else min(low,lo)
            high=hi if high is None else max(high,hi)
    return low,high


def box(delta,step,degree,*,singles_only=False,quick_axes=True):
    """A fixed joint threshold and absolute upper bounds on every time/field control."""
    blocks,indices,leb=field_cells(delta,step,degree)
    size=max(indices)+1
    data=np.zeros((2,size,size),dtype=object)
    caps=[0]*4
    error=0
    for i in indices:
        for j in indices:
            if j>i:
                continue
            means,r,control=node(i*step,j*step,'both',False)
            data[:,i,j]=data[:,j,i]=means
            error=max(r,error)
            for k,v in enumerate(control):
                caps[k]=max(caps[k],v)
            if not singles_only:
                for k,sw in enumerate(('A','B'),2):
                    _,_,v=node(i*step,j*step,sw,quick_axes)
                    caps[k]=max(caps[k],v[0])
    # |partial_i^(degree+1) C| <= (2T)^(degree+1) for either unattenuated mean.
    pad=UNIT*(1+leb)*factor(degree,2*T*step)
    upper=[ceil(alpha*(leb**2*v+2*pad)) for alpha,v in zip((SINGLE,SINGLE,ALPHA,ALPHA),caps)]
    result=dict(delta=str(delta),gridStep=str(step),degree=degree,fieldNodePairs=len(indices)*(len(indices)+1)//2,
                paramErrorPerMeanPico=ceil(pad),nodeErrorPerMeanPico=error,singleUpper=upper[:2])
    if singles_only:
        return result
    low,_=extrema(blocks,data[0])
    _,high=extrema(blocks,data[1])
    margin=pad+leb**2*error
    plus=floor(ALPHA*(low-margin))
    minus=ceil(ALPHA*(high+margin))
    threshold=round(F(plus+minus,2))
    sep=2*min(plus-threshold,threshold-minus)
    return dict(**result,axisUpper=upper[2:],plusLower=plus,minusUpper=minus,
                separation=sep,threshold=threshold,works=sep>UNIT//100>max(upper),
                shots5pct=ceil(F(24*UNIT**2,(sep-UNIT//100)**2)) if sep>UNIT//100 else None)


def window_obstruction(delta):
    """Upper bound on possible separation in either orientation at every time, using three field settings."""
    off,mat,den,leb=weights(DEG_T)
    count=int(T/HT)+DEG_T//2
    times=np.array([[abs(k+s) for s in off] for k in range(int(T/HT))])
    values=[]
    errors=[]
    for e0,e1 in ((0,0),(delta,0),(delta,delta)):
        n,edges,g,p=model(SIX,e0,e1,'both')
        means,err,_=conditional_gap(n,edges,g,[i for i,w in enumerate(g) if w],HT*count,count,[p],
                                    False,return_models=True)
        controls=means[:,:,0][:,times].astype(object)@mat.T
        pad=leb*err+factor(DEG_T,HT)*time_moment(tuple(edges),tuple(g),p)
        values.append(controls)
        errors.append(ceil(pad*UNIT*den))
    peaks=[]
    for high,low in ((0,1),(1,0)):
        pairs=[(a[high]-b[low]).max(axis=-1)+ea+eb
               for a,ea in zip(values,errors) for b,eb in zip(values,errors)]
        best=np.min(pairs,axis=0)
        peaks.append(ceil(ALPHA*int(max(best))/den))
    return dict(delta=str(delta),fieldMultipliers=[[0,0],[1,0],[1,1]],cellCount=len(times),
                orientedSeparationUpper=peaks,impossible=max(peaks)<UNIT//100)


def bilinear_unit_box():
    """Compare the old bilinear rule on the same in-box h=1/8 mean samples at T."""
    step=F(1,8)
    plus=2*UNIT
    minus=-2*UNIT
    for i in range(9):
        for j in range(i+1):
            means,err,_=node(i*step,j*step,'both',False)
            plus=min(plus,means[0]-err)
            minus=max(minus,means[1]+err)
    pad=ceil(UNIT*ALPHA*T**2*step**2)
    return dict(delta='1',gridStep='1/8',fieldNodePairs=45,perMeanPad=pad,
                separationLower=floor(ALPHA*(plus-minus))-2*pad)
