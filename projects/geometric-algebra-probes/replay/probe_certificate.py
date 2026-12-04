"""Integer audit for all X probes at a rational uniform time grid (small TFIM graphs)."""
from fractions import Fraction as F
import math

import numpy as np


def hadamard(values):
    a = values.copy()
    span = 1
    while span < a.shape[-1]:
        blocks = a.reshape(*a.shape[:-1], -1, 2, span)
        left = blocks[..., 0, :].copy()
        right = blocks[..., 1, :]
        blocks[..., 0, :] = left + right
        blocks[..., 1, :] = left - right
        span *= 2
    return a


def fixed_grid(n, edges, fields, horizon, count):
    """Return integer correlation numerators, denominator, and uniform rational error.

    Computational X basis: H has diagonal sum g_i x_i; ZZ flips a pair of bits.
    The power-series propagation and certificate use no floating point eigensystem.
    """
    size, width = 1 << n, 1 << (n-1)
    scale, read_scale = 1 << 46, 1 << 26
    step = horizon / count
    denominator = math.lcm(*(F(v).denominator for v in fields), *(F(e[2]).denominator for e in edges))
    weights = [int(F(w)*denominator) for _, _, w in edges]
    amplitudes = [int(F(v)*denominator) for v in fields]
    mass = sum(map(abs,weights)) + sum(map(abs,amplitudes))
    a = F(mass,denominator)*step
    if a > 1:
        raise ValueError("audit time grid too coarse for the propagation bound")
    order = 1
    while a**(order+1) / math.factorial(order+1) > F(1,10**16):
        order += 1
    tail = a**(order+1)/math.factorial(order+1)
    # At each recurrence, round each component to within one fixed-point unit.
    # ||roundoff||_2 <= 2*width/scale; subsequent term amplification <= exp(a) < 3.
    one_step = 2*tail + 6*order*width/F(scale)
    accumulated = count*one_step
    assert accumulated < 1  # induction gives ||current propagator|| <= 2
    # All int64 intermediate Taylor operations are bounded by round(sum |H| * 3*scale).
    assert step.numerator*max(1,mass)*3*scale + step.denominator*denominator*(order+1) < 2**62
    # Reporting a rounded matrix in the normalized Frobenius norm.
    rounding = F(2*math.isqrt(width-1)+2,read_scale)
    delta = accumulated + rounding
    assert delta < F(1,10) and size*read_scale**2*(1+delta)**2 < 2**62
    correlation_error = delta*(2+delta)
    coeff = np.zeros((count+1,size),dtype=np.int64)
    for parity in (0,1):
        states = [i for i in range(size) if i.bit_count()%2==parity]
        index = {x:i for i,x in enumerate(states)}
        flips = [(np.array([index[x^(1<<i)^(1<<j)] for x in states]),w)
                 for (i,j,_),w in zip(edges,weights)]
        diag = np.array([sum((-v if x&(1<<i) else v) for i,v in enumerate(amplitudes))
                         for x in states],dtype=np.int64)[:,None]
        xor = np.bitwise_xor.outer(states,states).ravel()
        perm = np.argsort(xor)
        labels, first = np.unique(xor[perm],return_index=True)
        real = np.eye(width,dtype=np.int64)*scale
        imag = np.zeros_like(real)
        def apply(mat):
            out = diag*mat
            for flip,w in flips:
                out += w*mat[flip]
            return out
        for tick in range(count+1):
            shrink = scale//read_scale
            r, z = (real+shrink//2)//shrink, (imag+shrink//2)//shrink
            power = (r*r+z*z).ravel()
            coeff[tick,labels] += np.add.reduceat(power[perm],first)
            if tick == count:
                break
            tr,ti = real,imag
            real,imag = tr.copy(),ti.copy()
            for j in range(1,order+1):
                div = denominator*step.denominator*j
                tr,ti = ((step.numerator*apply(ti)+div//2)//div,
                         (-step.numerator*apply(tr)+div//2)//div)
                real += tr
                imag += ti
    return hadamard(coeff), size*read_scale**2, correlation_error, order


def audit(n, edges, fields, horizon, count, masks, selected, tick, designs, eps, sampled=None):
    from math import ceil, floor
    positive,den,first,k = fixed_grid(n,edges,fields,horizon,count)
    negative,den2,second,_ = fixed_grid(n,[(a,b,-w if i==0 else w) for i,(a,b,w) in enumerate(edges)],
                                         fields,horizon,count)
    assert den==den2
    numerators = np.abs(positive-negative)
    if tick is None:
        tick=int(numerators[:,selected].argmax())
    scale = 10**9
    records = []
    def interval_at(mask,at):
        alpha = F(24,25)**(2*mask.bit_count())
        center = alpha*int(numerators[at,mask])/den
        err = alpha*(first+second)
        return floor(scale*max(F(0),center-err)),ceil(scale*(center+err))
    for mask in masks:
        visibility = F(24,25)**(2*mask.bit_count())
        err = visibility*(first+second)
        cut = sum(F(w)**2 for a,b,w in edges if ((mask>>a)^(mask>>b))&1)
        sample = visibility*int(numerators[:,mask].max())/den
        lo = max(F(0),sample-err)
        # For endpoints u,v in upper-rounded nanounits the interpolant is
        # <= (1-s)*u+s*v+K*s*(1-s), K=B*h^2/2. Maximize this quadratic exactly.
        series=np.array([ceil(scale*visibility*int(v)/den) for v in numerators[:,mask]],dtype=np.int64)
        left,right=series[:-1],series[1:]
        cap=ceil(scale*4*visibility*cut*(horizon/count)**2)
        bonus=np.maximum(0,cap-abs(left-right))
        assert cap**2+4*cap < 2**62
        height=np.maximum(left,right)+((bonus*bonus+4*cap-1)//(4*cap) if cap else 0)
        hi=int(height.max())+ceil(scale*err)
        records.append([mask,floor(scale*lo),hi])
        if mask==selected:
            achieved,_ = interval_at(mask,tick)
    ceiling = max(hi for _,_,hi in records)
    margins = {}
    for name,result in designs.items():
        lo,hi = interval_at(result['mask'],result['tick'])
        assert lo/scale-1e-12 <= result['gap'] <= hi/scale+1e-12
        assert ceiling-lo <= ceil(scale*eps)
        rejected=set(result['dropped'])
        if rejected:
            incumbent,at = result['cutoff']
            at_prune,_ = interval_at(incumbent,at)
            margins[name] = min(at_prune-hi for mask,_,hi in records if mask in rejected)
            assert margins[name]>0, "unresolved discarded candidate"
    maxdiff=None
    if sampled is not None:
        reference=numerators[:,masks].astype(float)/den
        maxdiff=float(np.max(abs(reference-abs(sampled))))
        assert maxdiff <= float(first+second)+1e-12
    return dict(units=scale, bounds=records, achieved=achieved, globalUpper=ceiling,selectedTick=tick,
                pruneMargins=margins,checkedGridValues=(count+1)*len(masks),maxGridDifference=maxdiff,
                unique=all(hi<achieved for m,_,hi in records if m!=selected),
                gridCorrelationErrorUpper=ceil(scale*(first+second)),taylorDegree=k)
