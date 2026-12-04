"""Convex two-line readout and a finite-sample certificate for the six-site ring."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, lcm

import numpy as np

from drift_score import DELTA, N, split_ranges
from finite_readout import PHI, UNIT, normal_tail_up, root_down
from offset_limits import exp_minus_upper
from reference_readout import tiles


B = F(1, 200)


def bias_support(w, slope, rho):
    """Support of bJ + (w-slope)*bT - w*bs on the bounded drift hexagon."""
    assert 0 <= rho <= 2*B and w >= 0
    return B + max(slope*B, slope*B+(w-slope)*rho, w*rho-slope*B)


@lru_cache(None)
def projection(w, slope, depth):
    late, lp = tiles(DELTA, 72)
    early, ep = tiles(DELTA, 54)
    den = lcm(w.denominator, slope.denominator)
    a, e = int((w-slope)*den), int(w*den)
    assert (den+abs(a)+e)*max(int(abs(late).max()), int(abs(early).max())) < 2**62
    net = (den*late[:,:,0]+a*late[:,:,1]-e*early[:,:,1]+den//2)//den
    pad = 1+ceil(F(den*int(lp[0])+abs(a)*int(lp[1])+e*int(ep[1]), den))
    lo, hi = split_ranges(net, pad, depth)
    return int(lo[:,0].min()), hi[:,1]


@lru_cache(None)
def moment_caps():
    def caps(tick):
        net, rad = tiles(DELTA, tick)
        return [F(int(abs(net[:,:,j]).max())+int(rad[j]), UNIT)+B for j in range(3)]
    joint, short, long = caps(72)
    return joint, short, long, caps(54)[1]


@lru_cache(None)
def sampling_bounds(w, t, b, h, f):
    q = 1-f
    joint, short, long, early = moment_caps()
    d = max(abs(w-t), abs(w-b))
    mu = joint+d*short+w*early
    upper = w*w/f+(1+d*d+2*d*long)/q
    lower = w*w/f+(1-2*d*long)/q-mu*mu
    early_max = w/f+mu
    late_max = (1+d)/q+mu
    ratio = late_max+max(F(0),early_max-late_max)*f*early_max**2/lower
    ratio = min(ratio,max(early_max,late_max))
    be = F(4748,10000)*ratio/root_down(N*lower)
    # Conditioning on the route and all observed short signs leaves independent
    # late joint bits on the same arithmetic lattice, even if their laws differ.
    cond = (long+joint)/(1-short)
    assert cond < 1 and q > F(9,10)
    pq = (1-cond**2)/4
    m = 9*N//10
    # For |u|<=1, sin(u/2) >= (23/24)*|u|/2. Integrate that
    # Gaussian over R. Outside [-1,1], use sin^2(u/2)>=(23/48)^2.
    pi_lower = F(314159,100000)
    atom = 1/root_down(2*pi_lower*m*pq*(F(23,24)**2))+F(1,10**14)
    assert 2*m*pq*F(23,48)**2 > 40
    assert 2*N*(q-F(m,N))**2 > 40
    assert exp_minus_upper(F(40)) < F(1,10**14)
    eh = exp_minus_upper(N*(q*h)**2/2)
    correction = F(1,10**14)+atom*eh*(2+(b-t)/(2*q*h))
    return upper, be, correction, min(correction,2*eh), atom


def bounds(w, t, b, knot, band, rho, depth, segments=1):
    """Return raw-score mean limits with all cell and feature bounds rounded out."""
    assert t <= b and band > 0
    inc = b-t
    pos = []
    neg = []
    for slope, intercept in [(t,F(0)), ((t+b)/2,inc*(band-knot)/2), (b,-inc*knot)]:
        low, high = projection(w, slope, depth)
        shift = bias_support(w,slope,rho)
        pos.append(floor(low-UNIT*(shift+intercept)))
        if slope == t or slope == b:
            neg.append(high+ceil(UNIT*(shift-intercept)))
    for j in range(1,segments):
        slope = t+inc*F(j,segments)
        _, high = projection(w,slope,depth)
        neg.append(high+ceil(UNIT*(bias_support(w,slope,rho)+(slope-t)*knot)))
    return min(pos), int(np.minimum.reduce(neg).max())


def risk(gap, variance, be):
    if gap <= 0:
        return F(1)
    return min(F(1), normal_tail_up(root_down(N*F(gap,UNIT)**2/variance))+be)


def certificate(w,t,b,knot,band,rho,depth,cut=None,route=None,segments=1):
    pos, neg = bounds(w,t,b,knot,band,rho,depth,segments)
    f = w/(1+2*w) if route is None else route
    var, be, correction, miss, atom = sampling_bounds(w,t,b,band,f)
    # A reproducible intercept approximation. All final tests use rational bounds.
    if cut is None:
        cut = (pos+neg)//2-floor(miss*UNIT/200)
    tails = [ceil(UNIT*(risk(pos-cut,var,be)+miss)), ceil(UNIT*risk(cut-neg,var,be))]
    return dict(cutPico=cut, posLowerPico=pos, negUpperPico=neg, riskUpperPico=tails,
                positiveCorrectionPico=ceil(UNIT*miss), atomUpperPico=ceil(UNIT*atom),
                berryEsseenPico=ceil(UNIT*be), varianceUpperPico=ceil(UNIT*var))


def predict(counts,w,t,b,knot,cut,route=None):
    """Exact counts -> plus if both raw affine scores clear their thresholds."""
    x = np.asarray(counts)
    if x.ndim == 0 or x.shape[-1] != 6 or x.dtype.kind not in 'iu' or (x>N).any() or (x<0).any():
        raise ValueError('expected six nonnegative integer counts')
    x = x.astype(np.int64)
    if (x.sum(axis=-1)!=N).any():
        raise ValueError('expected a million resets')
    f = w/(1+2*w) if route is None else route
    q = 1-f
    early = x[...,0]-x[...,1]
    joint, short = x[...,2:]@PHI[:,0], x[...,2:]@PHI[:,1]
    tests = []
    for slope, add in ((t,0),(b,-(b-t)*knot)):
        coeff = [w/f, 1/q, (w-slope)/q]
        den = lcm(*(v.denominator for v in coeff))
        a,j,s = [int(v*den) for v in coeff]
        assert (abs(a)+abs(j)+abs(s))*N < 2**62
        tests.append(a*early+j*joint+s*short >= ceil((F(cut,UNIT)+add)*N*den))
    return tests[0] & tests[1]
