"""Signed two-insertion Duhamel coefficients from separate, conditional Ising arcs."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, comb, factorial, floor, lcm

import numpy as np

from residual_arc import ALPHA,UNIT,response_caps,trajectory


@lru_cache(None)
def rule(length,remaining,order):
    """Exact interpolatory quadrature on integer nodes, normalized to unit mass.

    remaining=0 means uniform weight. Otherwise the weight is remaining-x
    on [0,length]. Numerical Legendre roots only choose rational nodes.
    """
    m=min(order,length+1)
    while m>=2:
        guess=(np.polynomial.legendre.leggauss(m)[0]+1)*length/2
        nodes=[]
        for j,x in enumerate(guess):
            low=nodes[-1]+1 if nodes else 0
            nodes.append(max(low,min(round(float(x)),length-(m-1-j))))
        weights=[]
        for node in nodes:
            poly=[1]
            den=1
            for other in nodes:
                if other==node:
                    continue
                poly=[a-other*b for a,b in zip([0]+poly,poly+[0])]
                den*=node-other
            value=sum(F(k*length**i,i+1) for i,k in enumerate(poly))
            if remaining:
                first=sum(F(k*length**(i+1),i+2) for i,k in enumerate(poly))
                value=(remaining*value-first)/(remaining-F(length,2))
            weights.append(value/den)
        if sum(map(abs,weights))<=2:
            assert sum(weights)==1
            return nodes,weights
        m-=1
    raise ArithmeticError('could not construct a stable grid quadrature')


@lru_cache(None)
def boundary_moments(spec,bit,order):
    """Bounds on ||ad_H^k X_boundary|| from the local off-diagonal blocks."""
    bonds,g,r,w,h=spec
    den=lcm(*(F(v).denominator for v in (*bonds,*g,w,h)))
    d=1<<len(bonds)
    idx=np.arange(d)
    z=[(1-2*((idx>>j)&1)).astype(object) for j in range(len(bonds))]
    base=sum((int(v*den)*z[j]*z[j+1] for j,v in enumerate(bonds[1:-1])),int(w*den)*z[r-1]*z[-1])
    field=[(idx^(1<<j),int(v*den)) for j,v in enumerate((*g,h)) if v]
    diag=[base+int(bonds[0]*den)*(1-2*(s&1))*z[0]+
          int(bonds[-1]*den)*(1-2*(s//2))*z[-2] for s in range(4)]
    out=[F(1)]+[F(0)]*order
    for s in (0,1):
        diff=diag[s][:,None]-diag[s^bit][None,:]
        mat=np.eye(d,dtype=object)
        for k in range(1,order+1):
            nxt=diff*mat
            for perm,v in field:
                nxt+=v*(mat[perm,:]-mat[:,perm])
            mat=nxt
            abs_m=abs(mat)
            out[k]=max(out[k],F(int(max(abs_m.sum(axis=1).max(),abs_m.sum(axis=0).max())),den**k))
    return out


def derivative_bounds(arcs,order):
    mass=sum(sum(map(abs,a[0]))+sum(map(abs,a[1]))+abs(a[3])+abs(a[4]) for a in arcs)
    bounds=[[],[]]
    for bit in (1,2):
        a,b=(boundary_moments(arc,bit,order) for arc in arcs)
        c=[min((2*mass)**k,sum(comb(k,j)*a[j]*b[k-j] for j in range(k+1))) for k in range(order+1)]
        bounds[0].append([c[k]/F(4**k) for k in range(order+1)])
        bounds[1].append([sum(comb(k,j)*c[j]*c[k-j] for j in range(k+1))/F(4**k) for k in range(order+1)])
    return tuple(tuple(map(max,zip(*side))) for side in bounds)


def composite(end,outer,step,derivatives,tolerance,order):
    all_weights={}
    def visit(start,stop):
        length=stop-start
        nodes,weights=rule(length,end-start if outer else 0,order)
        m=len(nodes)
        area=(F(length*(2*end-start-stop),end**2) if outer else F(length,end))
        # For interpolation at the *ideal* Chebyshev roots, the monic error
        # polynomial has sup norm 2*(interval_length/4)^m. The quadrature
        # integrates this comparison polynomial exactly whatever its own nodes.
        err=16*(1+sum(map(abs,weights)))*derivatives[int(outer)][m]*(step*length)**m/factorial(m)
        if err>tolerance and length>order:
            mid=start+length//2
            return visit(start,mid)+visit(mid,stop)
        for j,w in zip(nodes,weights):
            all_weights[start+j]=all_weights.get(start+j,0)+area*w
        return area*err
    error=visit(0,end)
    return all_weights,error


@lru_cache(None)
def cubature(tick,horizon,count,derivatives,tol,order):
    """(a,c) lattice nodes and dyadic triangle-integral weights."""
    step=F(horizon)/count
    t=tick*step
    target=F(tol)/(2*t*t)
    outer,err=composite(tick,True,step,derivatives,target,order)
    nodes=[]
    weights=[]
    grid=1<<42
    for a,w in outer.items():
        if not w:
            continue
        if a==tick:
            # Normalized inner integral remains f(t,0,0) at the tip.
            inner,e={0:F(1)},F(0)
        else:
            inner,e=composite(tick-a,False,step,derivatives,target,order)
        err+=abs(w)*e
        for c,v in inner.items():
            iw=round(t*t*w*v*grid/2)
            if iw:
                nodes.append((a,tick-a-c,c))
                weights.append(iw)
    # Include also nodes whose tiny weight was rounded to zero.
    weight_error=F(8*(tick+1)*(tick+2),4*grid)
    return np.array(nodes,dtype=int),np.array(weights,dtype=np.int64),err*t*t/2+weight_error


def arc_kernel(data,nodes,bit):
    """Four signed trace contrasts on a batch of shared histories, in (u,v) order."""
    a,b,c=nodes.T
    u,p=data['u'],data['p']
    dim=p.shape[-1]
    out=np.empty((len(a),2,2,2),dtype=np.complex128)
    for z in (0,1):
        w=z^bit
        uzH=u[b,z].conj().swapaxes(1,2)
        uw=u[b,w]
        for i,left in enumerate((z,w)):
            before=uw@p[a,left].conj()@uzH
            for j,right in enumerate((z,w)):
                tr=np.einsum('bij,bji->b',before,p[c,right])/dim
                out[:,z,i,j]=tr
    return out


def trace_error(data):
    # Operator-norm telescoping for four approximate factors; trace is normalized.
    # Double complex GEMM/einsum rounding: each norm is <1.01 in the audited
    # regime. Each dot of length d costs <= 16*d*u times product norms per
    # entry; two GEMMs and the trace contraction are covered by 256*d^2*u.
    u,p=data['uError'],data['pError']
    d=data['p'].shape[-1]
    if max(u,p)>F(1,100) or d>128:
        raise OverflowError('outside the contraction roundoff certificate')
    return (1+u)**2*(1+p)**2-1+F(256*d*d,1<<52)


def coefficients(arcs,horizon,count,tick,tol=F(1,100),order=16):
    """Trillionth intervals for [e_i^2] of each mean and of their signed difference."""
    if len(arcs)!=2 or count<1 or not 0<=tick<=count or horizon<=0 or tol<=0 or order<2:
        raise ValueError('need two arcs, a grid time in the window and a positive quadrature budget')
    t=F(horizon)*tick/count
    if not tick:
        return dict(time='0',terms=[[0,0],[0,0]],positive=[[0,0],[0,0]],
                    negative=[[0,0],[0,0]],nodes=0,radiusPico=0,integrationErrorPico=0)
    pts,weights,err=cubature(tick,F(horizon),count,derivative_bounds(arcs,order),tol,order)
    data=[trajectory(*spec,horizon,count,True) for spec in arcs]
    x,y=map(trace_error,data)
    per_node=8*(x+y+x*y)+F(1,10**11)
    # Quantize each real kernel to 10^-12; the final weighted sum is integral.
    radius=ceil(UNIT*ALPHA*(err+per_node*F(sum(abs(int(w)) for w in weights),1<<42)))
    all_terms=[[],[],[]]
    for bit in (1,2):
        totals=[0,0,0]
        for j in range(0,len(pts),96):
            block=pts[j:j+96]
            left,right=(arc_kernel(d,block,bit) for d in data)
            positive=(left*right).real.sum(axis=1)
            negative=(left[:,::-1]*right).real.sum(axis=1)
            for index,v in enumerate((positive-negative,positive,negative)):
                kernel=(v[:,0,1]+v[:,1,0]-v[:,0,0]-v[:,1,1])/2
                values=np.rint(kernel*UNIT).astype(np.int64)
                totals[index]+=sum(int(v)*int(w) for v,w in zip(values,weights[j:j+96]))
        for total,terms in zip(totals,all_terms):
            center=ALPHA*total/(1<<42)
            terms.append([floor(center)-radius,ceil(center)+radius])
    return dict(time=str(t),terms=all_terms[0],positive=all_terms[1],negative=all_terms[2],
                nodes=len(pts),radiusPico=radius,
                integrationErrorPico=ceil(UNIT*ALPHA*err))


def remainder_curve(arcs,horizon,count,power,which):
    """Per delta^power, for the first omitted term, with the two endpoint commutators kept."""
    if power<2 or power%2:
        raise ValueError('need an even order of at least two')
    if which not in ('both','A','B'):
        raise ValueError('readout must be both, A or B')
    a,b=(trajectory(*spec,horizon,count) for spec in arcs)
    # which is both or one arc. An unread arc has the identity probe and zero distance.
    if which!='both':
        silent=dict(delta=np.zeros_like(a['delta']))
        a,b=(a,silent) if which=='A' else (silent,b)
    f=response_caps(a,b,count)
    conv=np.convolve(np.array(f,dtype=object),np.array(f,dtype=object))
    alpha=ALPHA if which=='both' else F(24,25)**2
    step=F(horizon)/count
    factor=2*alpha*4**(power-2)*step**power/(UNIT*factorial(power))
    weights=[k**power-2*max(0,k-1)**power+max(0,k-2)**power for k in range(count+1)]
    integ=np.convolve(conv[:count],np.array(weights,dtype=object))[:count+1]
    return [ceil(factor*int(q)) for q in integ]


def controls(arcs,horizon,count,settings):
    result={}
    for i,name in enumerate(('A','B')):
        off=settings[name]['offLength']
        p=settings[name]['singlePower']
        # Axis joint readout has two leaf attenuations, single readout only one.
        rr=remainder_curve(arcs,horizon,count,2*off,name)[-1]
        result['axis'+name]=(2*off,ceil(F(24,25)**2*rr))
        result['single'+name]=(p,0 if p is None else remainder_curve(arcs,horizon,count,p,name)[-1])
    return result
