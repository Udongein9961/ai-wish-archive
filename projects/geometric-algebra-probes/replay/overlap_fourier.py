"""Finite-product Bayes overlap using the Fourier transform of exp(-|x|/2)."""
from fractions import Fraction as F
from itertools import combinations
from math import ceil,floor

from long_leaf_oracle import (N,UNIT,enclose,exp_interval,gaussian_tail,
                              sqrt_interval,tilted_moments)
from offset_limits import exp_minus_upper,log_ratio_bounds


def describe(laws):
    hl,hu,shift,vl,vu,_ = tilted_moments(laws)
    logs = log_ratio_bounds(laws)
    weights = [(a/hu,b/hl) for a,b in (sqrt_interval(p*q) for p,q in zip(*laws))]
    span = max(b for a,b in logs)-min(a for a,b in logs)
    third_lo = third_hi = F(0)
    for (a,b),(l,u) in zip(weights,logs):
        ends = [w*x**3 for w in (a,b) for x in (l-shift,u+shift)]
        third_lo += min(ends)
        third_hi += max(ends)
    third = max(abs(third_lo),abs(third_hi))
    pi_lo,pi_hi = F('3.14159'),F(22,7)
    high = []
    for i,j in combinations(range(len(logs)),2):
        d0 = max(0,logs[i][0]-logs[j][1],logs[j][0]-logs[i][1])
        if not d0:
            continue
        d1 = max(abs(logs[i][0]-logs[j][1]),abs(logs[i][1]-logs[j][0]))
        # |phi|^N <= exp(-A dist(t/P,Z)^2), P=2*pi/d.
        a = 8*N*weights[i][0]*weights[j][0]
        p0,p1 = 2*pi_lo/d1,2*pi_hi/d0
        assert p0>16
        # On [8,P/2] bound by the endpoint at 8 and integrate t^-2.
        # On [(k-1/2)P,(k+1/2)P] sum Gaussian peak areas with sum (k-1/2)^-2 < 5.
        first = exp_minus_upper(min(F(40),a*(8/p1)**2))/8
        peaks = 5*sqrt_interval(pi_hi/a)[1]/p0
        high.append(first+peaks)
    assert high and 8*span<F('.1')
    return hl,hu,shift,vl,vu,enclose(third)[1],enclose(span)[1],enclose(min(high))[1]


def overlap(experiments,counts=None,early_range=None):
    """For counts=None, bound all schedules of N independent reads of the listed types."""
    rows = [describe(laws) for laws in experiments]
    if counts is not None:
        assert sum(counts)==N and min(counts)>=0 and len(counts)==len(rows)
    if early_range is not None:
        assert counts is None and len(rows)==2 and 0<=early_range[0]<=early_range[1]<=N
    def total(values,fn):
        if early_range is not None:
            return fn(k*values[0]+(N-k)*values[1] for k in early_range)
        return N*fn(values) if counts is None else sum(n*v for n,v in zip(counts,values))
    def col(i,fn):
        return total([r[i] for r in rows],fn)
    # Bounds on -log(product of affinities) by 1-h <= -log(h) <= (1-h)/h.
    ah = total([(1-r[0])/r[0] for r in rows],max)
    al = total([1-r[1] for r in rows],min)
    hlo,hhi = 1/exp_interval(enclose(ah)[1])[1],1/exp_interval(enclose(al)[0])[0]
    vl,vu,shift = col(3,min),col(4,max),col(2,max)
    assert vl>100*max(r[4] for r in rows)
    # For |t|<=8 the pairwise cosine bound gives damping >= (1-.1^2/12)*V/2.
    # In the telescoping product removing one factor leaves > 99% of V.
    rate = F('.48')*vl
    fourth = total([r[6]**2*r[4]/24+r[4]**2/8 for r in rows],max)
    # Integrate t^3 and t^4 against the Gaussian damping, using 1/(t^2+1/4)<=4.
    low = 4*(col(5,max)/(12*rate**2)+fourth*3*F('1.773')/(8*rate**2*sqrt_interval(rate)[0]))
    # Weighted AM-GM bounds the mixed product by sum (count_j/N)*|phi_j|^N.
    high = col(7,max)/N+exp_minus_upper(min(F(40),32*vl))/8
    error = hhi*((low+high)/(2*F('3.14159'))+shift**2/(2*vl))
    gl = exp_interval(enclose(vu/8)[0])[0]*gaussian_tail(sqrt_interval(vu)[1]/2)[0]
    gu = exp_interval(enclose(vl/8)[1])[1]*gaussian_tail(sqrt_interval(vl)[0]/2)[1]
    return dict(riskPico=[floor(UNIT*(hlo*gl-error)),ceil(UNIT*(hhi*gu+error))],
                errorUpperPico=ceil(UNIT*error))
