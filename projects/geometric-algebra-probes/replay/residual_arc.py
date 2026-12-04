"""Certified response to two unknown boundary fields from frozen single-arc evolutions."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, factorial, floor, isqrt, lcm

import numpy as np
from residual_order import single_power


UNIT=10**12
ALPHA=F(24,25)**4
Q=1<<26


def root_ceil(n):
    r=isqrt(n)
    return r+int(r*r<n)


@lru_cache(None)
def trajectory(bonds,fields,root,bridge,leaf_field,horizon,count,history=False):
    """Arc sites 1..L-1 and one leaf. Boundary signs are (-1)^bit0, (-1)^bit1."""
    L=len(bonds)
    if L<2 or len(fields)!=L-1 or not 1<=root<L or count<1 or horizon<=0:
        raise ValueError('need a path with two ends and a positive time grid')
    if not bridge and not history:
        return dict(c=np.full((count+1,4),UNIT,dtype=np.int64),cError=0,
                    delta=np.zeros((count,2,4),dtype=np.int64),dimension=1)
    # A static leaf only needs two conditional evolutions on the internal spins.
    static=not leaf_field
    d=1<<(L-1 if static else L)
    idx=np.arange(d)
    zs=[1-2*((idx>>i)&1) for i in range(L-1 if static else L)]
    den=lcm(*(F(w).denominator for w in (*bonds,*fields,bridge,leaf_field)))
    integer=lambda w:int(F(w)*den)
    bw=list(map(integer,bonds))
    field=list(map(integer,fields))+([] if static else [integer(leaf_field)])
    lam=integer(bridge)
    boundary=np.arange(4)
    internal=sum((w*zs[i]*zs[i+1] for i,w in enumerate(bw[1:-1])),np.zeros(d,dtype=np.int64))
    diag=internal+bw[0]*(1-2*(boundary%2))[:,None]*zs[0]+bw[-1]*(1-2*(boundary//2))[:,None]*zs[L-2]
    if static:
        diag=np.concatenate([diag+lam*zs[root-1],diag-lam*zs[root-1]])
    else:
        diag=diag+lam*zs[root-1]*zs[-1]
    mass=sum(map(abs,bw))+sum(map(abs,field))+abs(lam)
    step=F(horizon)/count
    arg=step*F(mass,den)
    if arg>1:
        raise ValueError('time grid too coarse')
    degree=1
    while arg**(degree+1)/factorial(degree+1)>F(1,10**20):
        degree+=1
    scale=1<<50
    while 3*scale*max(1,mass)*step.numerator+den*step.denominator*(degree+1)>=2**62:
        scale//=2
    if scale<Q:
        raise OverflowError('insufficient Taylor precision')
    error=count*(2*arg**(degree+1)/factorial(degree+1)+F(6*d*degree,scale))+F(d,Q)
    if error>=F(1,20) or 12*d*Q*Q>=2**63:
        raise OverflowError('propagator or trace precision limit')
    op_error=2*error+error**2+F(d,Q)
    c_error=ceil(UNIT*op_error)+1
    flips=[(idx^(1<<i),g) for i,g in enumerate(field) if g]
    real=np.broadcast_to(scale*np.eye(d,dtype=np.int64),(len(diag),d,d)).copy()
    imag=np.zeros_like(real)
    def apply(v):
        out=diag[:,:,None]*v
        for perm,g in flips:
            out+=g*v[:,perm,:]
        return out
    c=np.zeros((count+1,4),dtype=np.int64)
    dist=np.zeros((count+1,2,4),dtype=np.int64)
    if history:
        full=2*d if static else d
        propagators=np.zeros((count+1,4,full,full),dtype=np.complex128)
        probes=np.zeros_like(propagators)
    shrink=scale//Q
    for tick in range(count+1):
        re=((real+shrink//2)//shrink).astype(np.float64)
        im=((imag+shrink//2)//shrink).astype(np.float64)
        if static:
            a,b=re[:4],im[:4]
            v,w=re[4:],im[4:]
        else:
            a,b=re,im
            v,w=re[:,idx^(d//2),:],im[:,idx^(d//2),:]
        # U†PU, or the off-diagonal leaf block U_+†U_-. All Q-grid dot
        # products are exact binary64 integers by column Cauchy-Schwarz.
        at,bt=a.swapaxes(1,2),b.swapaxes(1,2)
        pr=np.rint((at@v+bt@w)/Q).astype(np.int64)
        pi=np.rint((at@w-bt@v)/Q).astype(np.int64)
        if history:
            u=(re+1j*im)/Q
            op=(pr+1j*pi)/Q
            if static:
                propagators[tick,:,:d,:d]=u[:4]
                propagators[tick,:,d:,d:]=u[4:]
                probes[tick,:,:d,d:]=op
                probes[tick,:,d:,:d]=op.conj().swapaxes(1,2)
            else:
                propagators[tick]=u
                probes[tick]=op
        tr=pr[:,idx,idx if static else idx^(d//2)].sum(axis=1)
        for z,val in enumerate(tr):
            c[tick,z]=round(F(UNIT*int(val),d*Q))
        for i in range(2):
            flip=boundary^(1<<i)
            sq=((pr-pr[flip])**2+(pi-pi[flip])**2).sum(axis=(1,2))
            for z,val in enumerate(sq):
                dist[tick,i,z]=root_ceil(ceil(F(UNIT**2*int(val),d*Q**2)))+2*c_error
        if tick<count:
            tr,ti=real,imag
            real,imag=tr.copy(),ti.copy()
            for j in range(1,degree+1):
                divisor=den*step.denominator*j
                tr,ti=((step.numerator*apply(ti)+divisor//2)//divisor,
                       (-step.numerator*apply(tr)+divisor//2)//divisor)
                real+=tr
                imag+=ti
    curvature=4*abs(F(bridge))*(abs(F(bridge))+abs(F(fields[root-1]))+abs(F(leaf_field)))
    delta=np.minimum(2*UNIT,np.maximum(dist[1:],dist[:-1])+ceil(UNIT*curvature*step**2/4))
    result=dict(c=c,cError=c_error,delta=delta,dimension=d)
    if history:
        result.update(u=propagators,p=probes,uError=error,pError=op_error)
    return result


def response_caps(left,right,count):
    """Cell bounds in UNIT for the endpoint commutator, per unit box half-width."""
    # Account for conditional overlap of both arcs by the bound
    # 2-2*K_A*K_B <= (2-2*K_A)+(2-2*K_B). It holds under either flux.
    bounds=[]
    for j in range(count):
        v=0
        for k in range(2):
            norm=sum(int(x)**2 for x in left['delta'][j,k])+sum(int(x)**2 for x in right['delta'][j,k])
            v+=min(4*UNIT**2,(norm+3)//4)
        bounds.append(root_ceil(v))
    return bounds


def radius_curve(left,right,horizon,count):
    """Per-unit squared box radius. Both boundary fields satisfy |g| <= eps."""
    bounds=response_caps(left,right,count)
    conv=np.convolve(np.array(bounds,dtype=object),np.array(bounds,dtype=object))
    step=F(horizon)/count
    prefix=0
    result=[0]
    for j in range(count):
        # Each square of cells contributes area step^2; diagonal cells half that.
        result.append(ceil(ALPHA*step**2*(2*prefix+conv[j])/UNIT))
        prefix+=conv[j]
    return result


def leaf_protocol(arcs,horizon,count):
    """Joint-leaf readout for each switch setting, uniform over a symmetric field box."""
    settings={}
    for name,enabled in [('both',(1,1)),('A',(1,0)),('B',(0,1))]:
        data=[trajectory(bonds,fields,r,w*on,g,horizon,count)
              for (bonds,fields,r,w,g),on in zip(arcs,enabled)]
        # The two arcs use the same boundary coordinates. Each is separately
        # invariant under global reversal, so z=0 and z=1 represent both products.
        lo=[]; hi=[]; contrasts=[]; midpoints=[]; plus_above=[]
        for j in range(count+1):
            sums=[int(v['c'][j,0])+int(v['c'][j,1]) for v in data]
            diffs=[int(v['c'][j,0])-int(v['c'][j,1]) for v in data]
            midpoints.append(round(ALPHA*sums[0]*sums[1]/(4*UNIT)))
            plus_above.append(diffs[0]*diffs[1]>0)
            terms=[(abs(int(v['c'][j,0])-int(v['c'][j,1])),2*v['cError']) for v in data]
            (a,ea),(b,eb)=terms
            lo.append(floor(ALPHA*max(0,a-ea)*max(0,b-eb)/(2*UNIT)))
            hi.append(ceil(ALPHA*(a+ea)*(b+eb)/(2*UNIT)))
            contrasts.append((a+ea,b+eb))
        # |C_z''| <= 4 w^2. Linear interpolation of each signed contrast
        # costs at most w^2 h^2 on a cell, including when the peak is off-grid.
        extras=[ceil(UNIT*(F(horizon)*arc[3]*on/count)**2) for arc,on in zip(arcs,enabled)]
        window_upper=max(ceil(ALPHA*(max(x[0],y[0])+extras[0])*(max(x[1],y[1])+extras[1])/(2*UNIT))
                         for x,y in zip(contrasts,contrasts[1:]))
        new=radius_curve(*data,horizon,count)
        old=[ceil(UNIT*ALPHA*8*(F(horizon)*j/count)**2) for j in range(count+1)]
        off=next((len(arc[0]) for arc,on in zip(arcs,enabled) if not on),0)
        settings[name]=dict(lower=lo,upper=hi,windowUpper=window_upper,offLength=off,
                            local=[min(a,b) for a,b in zip(new,old)],globalBound=old)
        if name=='both':
            ea,eb=[v['cError'] for v in data]
            settings[name].update(midpoint=midpoints,plusAbove=plus_above,
                                  midpointError=ceil(ALPHA*(ea+eb+F(ea*eb,UNIT)))+1)
    for i,name in enumerate(('A','B')):
        settings[name]['singlePower']=single_power(tuple(arcs),i)
    return settings


def leakage_bound(length,horizon,e0,e1):
    """Attenuated axis bound from the total number of boundary-field uses."""
    p=2*length
    return min(2*ALPHA,ALPHA*(2*F(horizon))**p*
               ((abs(F(e0))+abs(F(e1)))**p+(abs(F(e0))-abs(F(e1)))**p)/factorial(p))


def certify(settings,horizon,eps,kind='combined'):
    eps=F(eps)
    on=settings['both']
    curve='local' if kind=='combined' else kind
    score=[lo-ceil(eps**2*r) for lo,r in zip(on['lower'],on[curve])]
    tick=int(np.argmax(score))
    axes={i:ceil(eps**2*settings[i][curve][-1]) for i in ('A','B')}
    single=axes.copy()  # Other arc's observable is the identity, even with its leaf attached.
    if kind=='combined':
        for i in axes:
            axes[i]=min(axes[i],ceil(UNIT*leakage_bound(settings[i]['offLength'],horizon,eps,eps)))
            p=settings[i]['singlePower']
            single[i]=0 if p is None else min(single[i],ceil(UNIT*leakage_bound(p//2,horizon,eps,eps)))
    single={i:ceil(F(v)/F(24,25)**2) for i,v in single.items()}
    works=score[tick]>UNIT//100 and max(axes.values())<UNIT//100
    margin=F(score[tick]-UNIT//100-2*on['midpointError'],UNIT)
    return dict(tick=tick,time=str(F(horizon)*tick/(len(score)-1)),bothLower=max(0,score[tick]),
                axisUpper=axes,singleUpper=single,guaranteed=works,exclusive=works and max(single.values())<UNIT//100,
                midpointPico=on['midpoint'][tick],midpointErrorPico=on['midpointError'],
                plusAbove=on['plusAbove'][tick],sufficientShots5pct=ceil(24/margin**2) if margin>0 else None)


def tolerated(settings,horizon,kind='combined',*,exclusive=False):
    """Greatest certified field radius on the 0..1 grid with spacing 10^-6."""
    low,high=0,10**6+1
    key='exclusive' if exclusive else 'guaranteed'
    if not certify(settings,horizon,0,kind)[key]:
        return None
    while high-low>1:
        mid=(low+high)//2
        if certify(settings,horizon,F(mid,10**6),kind)[key]:
            low=mid
        else:
            high=mid
    return low
