"""Finite-window X-probe certificates from local strong-spin blocks and weak-field differences."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import ceil, comb, factorial, lcm, prod

import numpy as np

from probe_certificate import hadamard

UNITS=10**12
PRODUCT_SCALE=1<<26


def reusable_step(diagonal,flips,denom,mass,step,count):
    """Integer-valued binary64 GEMMs on a fixed dyadic grid, with an operator-norm enclosure."""
    sectors,dim,_=diagonal.shape
    argument=F(mass,denom)*step
    if argument>1:
        raise ValueError("time step too coarse")
    order=1
    while argument**(order+1)/factorial(order+1)>F(1,10**18):
        order+=1
    fine=1<<46
    if 3*fine*max(1,mass)*max(1,step.numerator)+step.denominator*denom*(order+1)>=2**62:
        raise OverflowError("Taylor construction of the reusable step would overflow")
    ident=np.broadcast_to(np.eye(dim,dtype=np.int64),(sectors,dim,dim))
    tr=ident.copy()*fine
    ti=np.zeros_like(tr)
    re,im=tr.copy(),ti.copy()
    def apply(matrix):
        value=diagonal*matrix
        for perm,g in flips:
            value+=g*matrix[:,perm,:]
        return value
    for j in range(1,order+1):
        div=denom*step.denominator*j
        tr,ti=((step.numerator*apply(ti)+div//2)//div,(-step.numerator*apply(tr)+div//2)//div)
        re+=tr
        im+=ti
    shrink=fine//PRODUCT_SCALE
    sr=((re+shrink//2)//shrink).astype(np.float64)
    si=((im+shrink//2)//shrink).astype(np.float64)
    one=argument**(order+1)/factorial(order+1)+F(6*dim*order,fine)+F(dim,PRODUCT_SCALE)
    radius=count*(2*one+F(dim,PRODUCT_SCALE))
    if radius>=F(1,10):
        raise OverflowError("reused-step roundoff budget is too large")

    def samples():
        real=ident.astype(np.float64)*PRODUCT_SCALE
        imag=np.zeros_like(real)
        for j in range(count+1):
            yield real.astype(np.int64),imag.astype(np.int64)
            if j<count:
                # Cauchy-Schwarz bounds the sum of absolute real products per
                # component by 1.1²*scale² < 2^53, including GEMM partial sums.
                real,imag=(np.rint((sr@real-si@imag)/PRODUCT_SCALE),
                           np.rint((sr@imag+si@real)/PRODUCT_SCALE))
    return samples(),radius


def subsets(sites,degree):
    for size in range(min(len(sites),degree)+1):
        yield from combinations(sites,size)


def anchored_weights(weak,degree):
    """Expand the sum of all zero-anchored differences through the requested degree."""
    if degree>=len(weak):
        return {tuple(weak):1}
    return {s:(-1)**(degree-len(s))*comb(len(weak)-len(s)-1,degree-len(s))
            for s in subsets(weak,degree)}


def tail_coefficient(fields,weak,degree):
    # Bound on the signed two-model gap. Multiply by |t|^(2*(degree+1)).
    r=degree+1
    return 2**(r+1)*sum(prod(F(fields[i])**2 for i in subset)
                         for subset in combinations(weak,r))


def conditional_gap(n,edges,fields,active,horizon,count,masks,reuse_step=False,*,return_models=False,
                    wide_precision=False):
    """Fixed-point propagation restricted to active spins; other spins are classical labels.

    Return signed gap centers in trillionths and a rational uniform absolute error.
    With return_models, return the two unsigned-by-hypothesis mean arrays (+, −)
    before differencing, with a uniform error bound for each.
    """
    active=tuple(sorted(active))
    dim=1<<len(active)
    total=1<<n
    order=active+tuple(i for i in range(n) if i not in active)
    packed=np.arange(total)
    physical=sum(((packed>>j)&1)<<i for j,i in enumerate(order))
    inverse=np.empty(total,dtype=int)
    inverse[physical]=packed
    columns=inverse[masks]
    # Quotient by global flip when the highest packed bit is a spectator.
    size=total if len(active)==n else total//2
    if reuse_step and 2*size*PRODUCT_SCALE>=2**62:
        raise OverflowError("reused-step Walsh coefficients exceed int64 safety margin")
    columns=np.where(columns<size,columns,columns^(total-1))
    physical=physical[:size]
    denom=lcm(*(F(w).denominator for _,_,w in edges),*(F(fields[i]).denominator for i in active))
    weights=[int(F(w)*denom) for _,_,w in edges]
    amplitudes=[int(F(fields[i])*denom) for i in active]
    if wide_precision:
        if reuse_step:
            raise ValueError("wide precision requires the integer Taylor recurrence")
        physical=physical.astype(object)
    energy=sum(w*(1-2*(((physical>>a)^(physical>>b))&1))
               for (a,b,_),w in zip(edges,weights))
    a,b,_=edges[0]
    edge=weights[0]*(1-2*(((physical>>a)^(physical>>b))&1))
    step=F(horizon)/count
    mass=sum(map(abs,weights))+sum(map(abs,amplitudes))
    argument=F(mass,denom)*step
    if argument>1:
        raise ValueError("use a finer time grid; the fixed-point recurrence requires h||H|| <= 1")
    degree=1
    while argument**(degree+1)/factorial(degree+1)>F(1,10**18):
        degree+=1
    tail=argument**(degree+1)/factorial(degree+1)
    scale=1<<50
    while not wide_precision and scale and (3*scale*max(1,mass)*max(1,step.numerator)
                     +step.denominator*denom*(degree+1)>=2**62 or 2*size*scale>=2**62):
        scale//=2
    if wide_precision:
        scale=1<<72
    if not scale:
        raise OverflowError("input exceeds the fixed-point arithmetic limit")
    # One step has Taylor remainder <= 2*tail while the numerical input has norm <= 2.
    # Rounding a complex term costs <= 2*dim/scale in operator norm; each error
    # propagates through subsequent Taylor terms with amplification < exp(1) < 3.
    err=count*(2*tail+F(6*dim*degree,scale))
    if err>=F(1,10):
        raise OverflowError("insufficient working precision")
    local=np.arange(dim)
    shifted=local[:,None]^local
    flips=[(local^(1<<i),g) for i,g in enumerate(amplitudes) if g]
    # Arbitrary-precision squares after the first Walsh transform avoid readout rounding.
    # The default recurrence stays in int64; wide_precision uses Python integers.
    sums=np.zeros((2 if return_models else 1,count+1,len(masks)),dtype=object)
    for index,diagonal in enumerate((energy,energy-2*edge)):
        exact=sums[index if return_models else 0]
        model=1 if return_models or index==0 else -1
        diag=diagonal.reshape(-1,dim,1)
        shape=(size//dim,dim,dim)
        real=np.broadcast_to(scale*np.eye(dim,dtype=object if wide_precision else np.int64),shape).copy()
        imag=np.zeros_like(real)
        def apply(matrix):
            result=diag*matrix
            for flip,g in flips:
                result+=g*matrix[:,flip,:]
            return result
        def read(matrix):
            lanes=matrix[:,local[None,:],shifted].transpose(1,0,2).reshape(dim,size)
            return hadamard(lanes).astype(object)
        if reuse_step:
            samples,err=reusable_step(diag,flips,denom,mass,step,count)
            for tick,(rr,ii) in enumerate(samples):
                xr,xi=read(rr),read(ii)
                exact[tick]+=model*hadamard((xr*xr+xi*xi).sum(axis=0))[columns]
            continue
        for tick in range(count+1):
            xr,xi=read(real),read(imag)
            power=(xr*xr+xi*xi).sum(axis=0)
            exact[tick]+=model*hadamard(power)[columns]
            if tick==count:
                break
            tr,ti=real,imag
            real,imag=tr.copy(),ti.copy()
            for j in range(1,degree+1):
                div=denom*step.denominator*j
                tr,ti=((step.numerator*apply(ti)+div//2)//div,
                       (-step.numerator*apply(tr)+div//2)//div)
                real+=tr
                imag+=ti
    read_scale=PRODUCT_SCALE if reuse_step else scale
    den=(size*read_scale)**2
    centers=(((sums if return_models else sums[0])*UNITS+den//2)//den).astype(np.int64)
    radius=(1 if return_models else 2)*err*(2+err)+F(1,2*UNITS)
    return centers,radius,dict(blockDimension=dim,spectatorBlocks=size//dim,taylorDegree=degree,
                               fractionBits=read_scale.bit_length()-1)


def moments24(edges,fields,mask):
    """Local Pauli contractions for the second and fourth derivative bounds of the gap."""
    cut=[(a,b,F(w)) for a,b,w in edges if ((mask>>a)^(mask>>b))&1]
    second=8*sum(w*w for _,_,w in cut)
    fourth=0
    for model in (1,-1):
        cross=[((1<<a)|(1<<b),2*w*(model if (a,b)==tuple(edges[0][:2]) else 1))
               for a,b,w in cut]
        diagonal=Counter()
        for x,v in cross:
            for y,w in cross:
                diagonal[x^y]+=v*w
        fourth+=sum(v*v for v in diagonal.values())
        fourth+=16*sum(w*w*(F(fields[a])**2+F(fields[b])**2) for a,b,w in cut)
    return second,fourth


def cubic_controls(offset):
    """Bernstein controls on one grid interval for a cubic on four equispaced nodes."""
    controls=[]
    for vertex in range(4):
        x=offset+int(vertex>=2)
        tangent=[0,F(1,3),-F(1,3),0][vertex]
        weights=[]
        for i in range(4):
            others=[j for j in range(4) if j!=i]
            divisor=prod(i-j for j in others)
            derivative=F(sum(prod(x-j for j in others if j!=k) for k in others),divisor)
            weights.append(int(x==i)+tangent*derivative)
        controls.append(weights)
    return controls


def envelope(centers,numerical,coeff_norm,tail,degree,horizon,masks,derivatives,subcount,
             interval_caps=False):
    count=len(centers)-1
    if subcount<3 or count%subcount:
        raise ValueError("need at least four equidistant nodes and an integral grid stride")
    y=centers[::count//subcount]
    t=F(horizon)
    h=t/subcount
    # Work in outward-rounded integer trillionths; common control denominator is 18.
    analytic=np.array([ceil(UNITS*tail*(j*h)**(2*(degree+1))) for j in range(subcount+1)],
                      dtype=object)
    numerical=ceil(UNITS*numerical)
    sample_radius=analytic+numerical
    centers_int=y.astype(object)
    node_lower=np.maximum(0,abs(centers_int)-sample_radius[:,None])
    lower=node_lower.max(axis=0)
    second=np.array([ceil(UNITS*d2*h*h/8) for d2,_ in derivatives],dtype=object)
    fourth=np.array([ceil(UNITS*d4*h**4/24) for _,d4 in derivatives],dtype=object)
    by_interval=np.empty((subcount,len(masks)),dtype=object)
    for offset in range(3):
        starts=[j-offset for j in range(subcount) if j-min(max(j-1,0),subcount-3)==offset]
        if not starts:
            continue
        index=np.asarray(starts)[:,None]+np.arange(4)
        nodes=centers_int[index]
        uncertainty=sample_radius[index]
        true_cap=approx_cap=0
        for weights in cubic_controls(offset):
            assert all((18*w).denominator==1 if isinstance(w,F) else True for w in weights)
            w=np.array([int(18*v) for v in weights],dtype=object)
            height=abs((nodes*w[None,:,None]).sum(axis=1))
            true_cap=np.maximum(true_cap,(height+(uncertainty*abs(w)).sum(axis=1)[:,None]+17)//18)
            approx_cap=np.maximum(approx_cap,(height+numerical*sum(abs(w))+17)//18)
        # Two sound ways to charge the truncation: at the true curve's samples,
        # or once on the whole interval after interpolating the proxy itself.
        true_cap=true_cap+fourth
        end=np.asarray(starts)+offset+1
        approx_cap=approx_cap+coeff_norm*fourth+analytic[end,None]
        linear=np.maximum(abs(centers_int[end-1])+sample_radius[end-1,None],
                          abs(centers_int[end])+sample_radius[end,None])+second
        by_interval[end-1]=np.minimum(np.minimum(true_cap,approx_cap),linear)
    bounds=[]
    for p,lo,hi in zip(masks,lower,by_interval.max(axis=0)):
        alpha=F(24,25)**(2*p.bit_count())
        bounds.append([p,int(alpha*int(lo)),min(ceil(UNITS*2*alpha),ceil(alpha*int(hi)))])
    incumbent=max(lo for _,lo,_ in bounds)
    possible=[i for i,(_,_,hi) in enumerate(bounds) if hi>=incumbent]
    tick_ranges={}
    for i in possible:
        mask=masks[i]
        alpha=F(24,25)**(2*mask.bit_count())
        ranges=[]
        for j,cap in enumerate(by_interval[:,i]):
            if ceil(alpha*int(cap))>=incumbent:
                if ranges and ranges[-1][1]==j:
                    ranges[-1][1]=j+1
                else:
                    ranges.append([j,j+1])
        tick_ranges[str(mask)]=ranges
    chosen=next(i for i,(_,lo,_) in enumerate(bounds) if lo==incumbent)
    result=dict(lower=incumbent,upper=max(hi for _,_,hi in bounds),bounds=bounds,
                possiblePeakTicks=tick_ranges,witness=[masks[chosen],int(node_lower[:,chosen].argmax())])
    if interval_caps:
        result['unattenuatedIntervalCaps']=by_interval.tolist()
    return result


def certify(n,edges,fields,horizon,k,base,levels=(0,1),count=64,subcounts=None,reuse_step=False):
    """Build local-only signed approximations and rigorously bracket each continuous peak."""
    base=tuple(sorted(base))
    if not 1<=k<=n or len(fields)!=n or len(set(base))!=len(base) or any(i<0 or i>=n for i in base):
        raise ValueError("invalid graph size, probe budget or retained sites")
    if not edges or F(horizon)<0 or count<3:
        raise ValueError("a target edge and a nonnegative window with at least four nodes are required")
    pairs=[tuple(sorted((a,b))) for a,b,_ in edges]
    if len(set(pairs))!=len(pairs) or any(a==b or a<0 or b>=n for a,b in pairs):
        raise ValueError("couplings must describe a simple graph")
    weak=tuple(i for i,g in enumerate(fields) if i not in base and g)
    masks=[p for p in range(1,1<<n) if p.bit_count()<=k]
    derivatives=[moments24(edges,fields,p) for p in masks]
    subcounts=(count,) if subcounts is None else subcounts
    cache={}
    reports={}
    approximations={}
    for level in levels:
        if level<0:
            raise ValueError("negative truncation degree")
        coeff=anchored_weights(weak,level)
        coeff_norm=sum(map(abs,coeff.values()))
        if 3*UNITS*coeff_norm>2**62:
            raise OverflowError("combination coefficients exceed int64 safety margin")
        approximation=np.zeros((count+1,len(masks)),dtype=np.int64)
        numerical=F(0)
        for selected,c in coeff.items():
            if selected not in cache:
                cache[selected]=conditional_gap(n,edges,fields,base+selected,horizon,count,masks,reuse_step)
            points,rad,_=cache[selected]
            approximation+=c*points
            numerical+=abs(c)*rad
        tail=tail_coefficient(fields,weak,level)
        grids={}
        for subcount in subcounts:
            grids[str(subcount)]=envelope(approximation,numerical,coeff_norm,tail,level,
                                          horizon,masks,derivatives,subcount)
        reports[str(level)]=dict(terms=len(coeff),maxBlock=max(cache[s][2]['blockDimension'] for s in coeff),
                                 numericRadius=str(numerical),truncationAtT=str(tail*F(horizon)**(2*(level+1))),
                                 l1Weights=coeff_norm,grids=grids)
        approximations[level]=(approximation,numerical,tail)
    return dict(units=UNITS,base=list(base),weak=list(weak),levels=reports,
                localSubmodels=len(cache),masks=len(masks)),approximations
