"""Exact single-portal reduction for transverse Ising probe autocorrelations."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, floor, gcd, lcm

import numpy as np

from local_field_certificate import UNITS, certify, conditional_gap, envelope, moments24


def split_at(n, edges, fields, portal):
    """Identify the component containing the target after deleting the proposed portal."""
    if not edges or len(fields)!=n or not 0<=portal<n:
        raise ValueError("invalid model or portal")
    adj=[set() for _ in fields]
    for a,b,_ in edges:
        if not (0<=a<n and 0<=b<n) or a==b or b in adj[a]:
            raise ValueError("a simple graph is required")
        adj[a].add(b)
        adj[b].add(a)
    def reachable(start, forbidden):
        seen={start}
        stack=[start]
        while stack:
            for v in adj[stack.pop()]:
                if v!=forbidden and v not in seen:
                    seen.add(v)
                    stack.append(v)
        return seen
    a,b,_=edges[0]
    if len(reachable(a,None))!=n:
        raise ValueError("supply a connected input graph")
    core=reachable(b if a==portal else a,portal)|{portal}
    vertices=sorted(core)
    index={v:i for i,v in enumerate(vertices)}
    inside=[]
    outside=[]
    for a,b,w in edges:
        if a in core and b in core:
            inside.append((index[a],index[b],w))
        else:
            outside.append((a,b,w))
    return vertices,inside,outside


def pack(mask,vertices):
    return sum(((mask>>v)&1)<<i for i,v in enumerate(vertices))


def rank_certificate(n,edges,fields,portal,k,horizon,base,degree=2,count=128):
    """Bracket the best readout on the entire graph without enumerating its masks."""
    vertices,inside,outer=split_at(n,edges,fields,portal)
    if not outer or not 1<=k<=n or any(v not in vertices for v in base):
        raise ValueError("need an external component, valid budget and core base fields")
    idx=vertices.index(portal)
    g=[fields[v] if v!=portal else 0 for v in vertices]
    report,_=certify(len(vertices),inside,g,horizon,min(k,len(vertices)),
                     [vertices.index(v) for v in base],levels=(degree,),count=count)
    compact=report['levels'][str(degree)]['grids'][str(count)]
    allowed=compact['possiblePeakTicks']
    avoids=all(not (int(m)>>idx)&1 for m in allowed)
    # Every core-only probe avoiding the portal has the identity as its outside probe.
    lo=max((a for m,a,_ in compact['bounds'] if not (m>>idx)&1),default=0)
    penalty=ceil(UNITS*4*F(24,25)**2*F(horizon)**2*F(fields[portal])**2)
    roots=[sum(((int(m)>>i)&1)<<v for i,v in enumerate(vertices)) for m in allowed]
    equal=not fields[portal] and avoids and lo>0
    return dict(core=vertices,outerEdges=len(outer),candidates=sum(comb(n,j) for j in range(1,k+1)),
                coreCandidates=report['masks'],coreSurvivors=sorted(roots),
                lower=max(0,lo-penalty),upper=min(ceil(2*F(24,25)**2*UNITS),compact['upper']+penalty),
                freezingAllowance=penalty,sameOptimumAndArgmax=bool(equal),compact=compact)


def _weighted_steps(frequencies):
    hist={0:1}
    for value in frequencies:
        nxt=Counter()
        for energy,multiplicity in hist.items():
            nxt[energy+value]+=multiplicity
            nxt[energy-value]+=multiplicity
        hist=nxt
    return hist


def static_histogram(edges,mask):
    """Normalized energy law of a static probe cut, in units of 1/denom.

    On trees the edge products are independent. On cyclic components, condition
    on the smaller color class and sum the other spins independently.
    """
    cut=[(a,b,F(w)) for a,b,w in edges if ((mask>>a)^(mask>>b))&1 and w]
    denom=lcm(*(w.denominator for _,_,w in cut))
    adj=defaultdict(list)
    for a,b,w in cut:
        v=int(w*denom)
        adj[a].append((b,v))
        adj[b].append((a,v))
    hist={0:1}
    unseen=set(adj)
    while unseen:
        seed=next(iter(unseen))
        stack=[seed]
        unseen.remove(seed)
        vertices=[]
        while stack:
            node=stack.pop()
            vertices.append(node)
            for v,_ in adj[node]:
                if v in unseen:
                    stack.append(v)
                    unseen.remove(v)
        weights=[w for a in vertices for b,w in adj[a] if a<b]
        if len(weights)==len(vertices)-1:
            component=_weighted_steps(weights)
        else:
            colors=[[a for a in vertices if (mask>>a)&1==bit] for bit in (0,1)]
            left,right=sorted(colors,key=len)
            component=Counter()
            for signs in product((1,-1),repeat=len(left)-1):
                z=dict(zip(left,(1,)+signs))
                component.update(_weighted_steps(sum(w*z[a] for a,w in adj[b]) for b in right))
        merged=Counter()
        for x,m in hist.items():
            for y,s in component.items():
                merged[x+y]+=m*s
        hist=merged
    common=gcd(*hist.values())
    return denom,{x:v//common for x,v in sorted(hist.items())}


def cos_bounds(x):
    """Outward endpoints in 2^-60 units for rational input, using Taylor and doubling."""
    scale=1<<60
    x=abs(F(x))
    halves=0
    while x>1:
        x/=2
        halves+=1
    term=value=F(1)
    j=0
    while True:
        j+=1
        term*=-x*x/((2*j-1)*(2*j))
        if abs(term)*scale<1:
            break
        value+=term
    lo=floor(min(value,value+term)*scale)
    hi=ceil(max(value,value+term)*scale)
    for _ in range(halves):
        low_sq=0 if lo<=0<=hi else min(lo*lo,hi*hi)
        high_sq=max(lo*lo,hi*hi)
        lo=max(-scale,2*low_sq//scale-scale)
        hi=min(scale,(2*high_sq+scale-1)//scale-scale)
    return lo,hi


def _interval_product(a,b):
    scale=1<<60
    corners=[x*y for x in a for y in b]
    return max(-scale,min(corners)//scale),min(scale,-((-max(corners))//scale))


def _phase_grid(edges,mask,horizon,count):
    cut=[(a,b,F(w)) for a,b,w in edges if ((mask>>a)^(mask>>b))&1 and w]
    parents={}
    def root(v):
        parents.setdefault(v,v)
        while parents[v]!=v:
            parents[v]=parents[parents[v]]
            v=parents[v]
        return v
    forest=True
    for a,b,_ in cut:
        a,b=root(a),root(b)
        if a==b:
            forest=False
            break
        parents[a]=b
    scale=1<<60
    bounds=[]
    caps=[scale]*count
    if forest:
        multiplicities=Counter(abs(w) for _,_,w in cut)
        v=sum(w*w*m for w,m in multiplicities.items())
        mu2=4*v
        mu4=16*(3*v*v-2*sum(w**4*m for w,m in multiplicities.items()))
        cosines={w:[cos_bounds(2*F(horizon)*j*w/count) for j in range(count+1)]
                 for w in multiplicities}
        for j in range(count+1):
            result=(scale,scale)
            cap=(scale,scale)
            for w,m in multiplicities.items():
                power=cosines[w][j]
                if j<count:
                    # Linear interpolation error for one cosine on this time cell.
                    curvature=ceil(scale*(2*w*F(horizon)/count)**2/8)
                    u=min(scale,max(map(abs,power+cosines[w][j+1]))+curvature)
                    cap_power=(0,u)
                while m:
                    if m&1:
                        result=_interval_product(result,power)
                        if j<count:
                            cap=_interval_product(cap,cap_power)
                    m//=2
                    if m:
                        power=_interval_product(power,power)
                        if j<count:
                            cap_power=_interval_product(cap_power,cap_power)
            bounds.append(result)
            if j<count:
                caps[j]=cap[1]
        return bounds,mu2,mu4,caps
    unit,hist=static_histogram(cut,mask)
    freq=Counter()
    for energy,c in hist.items():
        freq[abs(energy)]+=c
    mass=sum(freq.values())
    mu2=sum(c*F(2*w,unit)**2 for w,c in freq.items())/mass
    mu4=sum(c*F(2*w,unit)**4 for w,c in freq.items())/mass
    for j in range(count+1):
        lo=hi=0
        for w,c in freq.items():
            a,b=cos_bounds(2*F(horizon)*j*w/(count*unit))
            lo+=c*a
            hi+=c*b
        bounds.append((lo//mass,-((-hi)//mass)))
    extra=ceil(scale*mu2*(F(horizon)/count)**2/8)
    caps=[min(scale,max(map(abs,a+b))+extra) for a,b in zip(bounds,bounds[1:])]
    return bounds,mu2,mu4,caps


def static_probe(n,edges,fields,portal,mask,horizon,count,reuse_step=False):
    """Certified signed samples and continuous peak for one probe with a static exterior."""
    if not 0<mask<1<<n or F(horizon)<0 or count<3:
        raise ValueError("invalid probe or time grid")
    vertices,inside,outside=split_at(n,edges,fields,portal)
    core=set(vertices)
    if fields[portal] or any(g for j,g in enumerate(fields) if j not in core):
        raise ValueError("a static portal and exterior are required for this waveform")
    p=pack(mask,vertices)
    g=[fields[v] for v in vertices]
    active=[i for i,v in enumerate(g) if v]
    samples,rad,_=conditional_gap(len(g),inside,g,active,horizon,count,[p],reuse_step=reuse_step)
    phase,mu2,mu4,caps=_phase_grid(outside,mask,horizon,count)
    weight=1<<60
    error=F(0)
    result=np.empty_like(samples)
    for j,(lo,hi) in enumerate(phase):
        center=F(lo+hi,2*weight)
        result[j,0]=round(int(samples[j,0])*center)
        error=max(error,F(hi-lo,weight))
    # |true gap| <= 2 and the central attenuation has magnitude <= 1.
    core_rad=rad
    rad+=error+F(1,2*UNITS)
    c2,c4=moments24(inside,g,p)
    derivatives=(c2+2*mu2,c4+6*c2*mu2+2*mu4)
    interval=envelope(result,rad,1,0,0,horizon,[mask],[derivatives],count,interval_caps=True)
    core_window=envelope(samples,core_rad,1,0,0,horizon,[p],[(c2,c4)],count,interval_caps=True)
    alpha=F(24,25)**(2*mask.bit_count())
    node_caps=[ceil(alpha*min(F(core[0]*bound,weight),whole[0]))
               for core,bound,whole in zip(core_window['unattenuatedIntervalCaps'],caps,
                                            interval.pop('unattenuatedIntervalCaps'),strict=True)]
    interval['momentOnlyUpper']=interval['upper']
    interval['upper']=interval['bounds'][0][2]=min(interval['upper'],max(node_caps))
    ranges=[]
    for j,cap in enumerate(node_caps):
        if cap>=interval['lower']:
            if ranges and ranges[-1][1]==j:
                ranges[-1][1]=j+1
            else:
                ranges.append([j,j+1])
    interval['possiblePeakTicks']={str(mask):ranges}
    return result,rad,interval


def static_batch_grid(n,edges,fields,portal,masks,horizon,count):
    """Signed grid for many specified X probes, sharing quantum blocks and static cut factors."""
    vertices,inside,outside=split_at(n,edges,fields,portal)
    core=set(vertices)
    if fields[portal] or any(g for j,g in enumerate(fields) if j not in core):
        raise ValueError("a static exterior is required")
    if not masks or any(p<=0 or p.bit_length()>n for p in masks):
        raise ValueError("provide nonempty probes on this graph")
    g=[fields[v] for v in vertices]
    projected=[pack(p,vertices) for p in masks]
    qs=sorted(set(projected))
    columns={p:i for i,p in enumerate(qs)}
    quantum,rad,_=conditional_gap(len(g),inside,g,[i for i,v in enumerate(g) if v],horizon,count,qs)
    adj=defaultdict(list)
    for a,b,w in outside:
        adj[a].append((b,w))
        adj[b].append((a,w))
    # The connected exterior includes the portal whenever it has edges.
    tree=len(outside)==len(adj)-1
    phase_cache={}
    readout=np.empty((count+1,len(masks)),dtype=np.int64)
    radius=F(0)
    for col,(p,q) in enumerate(zip(masks,projected)):
        cut=[]
        bits=p
        while bits:
            bit=bits&-bits
            a=bit.bit_length()-1
            for b,w in adj.get(a,()):
                if not (p>>b)&1:
                    cut.append((a,b,w))
            bits-=bit
        signature=(tuple(sorted(Counter(abs(w) for _,_,w in cut).items())) if tree else
                   tuple(sorted((min(a,b),max(a,b),w) for a,b,w in cut)))
        if signature not in phase_cache:
            phase,*_=_phase_grid(cut,p,horizon,count)
            factors=[round(F((lo+hi)*UNITS,2**61)) for lo,hi in phase]
            width=F(max(hi-lo for lo,hi in phase),2**60)
            phase_cache[signature]=np.array(factors,dtype=object)
            radius=max(radius,width+F(1,UNITS))
        products=quantum[:,columns[q]].astype(object)*phase_cache[signature]
        readout[:,col]=(products+UNITS//2)//UNITS
    return readout,rad+radius+F(1,2*UNITS),dict(coreProbes=len(qs),phaseTables=len(phase_cache))
