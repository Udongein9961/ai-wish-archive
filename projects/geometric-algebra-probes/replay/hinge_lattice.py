"""Integer convolution bounds for the released eight-bin policy on its diagonal law."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, isqrt

import numpy as np

from drift_score import DELTA,N
from finite_readout import PHI,UNIT
from offset_limits import exp_minus_upper
from reference_experiment import point_box


SCALE = 10**13
# Each prime has primitive root 3 and supports transforms of length 2^21.
PRIMES = (998244353,1004535809,469762049)


@lru_cache(None)
def permutation(n):
    perm = np.array([0],dtype=np.int32)
    while len(perm)<n:
        perm = np.r_[2*perm,2*perm+1]
    return perm


@lru_cache(None)
def roots(prime,half,inverse):
    r = pow(3,(prime-1)//(2*half),prime)
    if inverse:
        r = pow(r,-1,prime)
    vals = np.array([1],dtype=np.int64)
    while len(vals)<half:
        vals = np.r_[vals,vals*pow(r,len(vals),prime)%prime]
    return vals


def transform(vec,p,inverse=False):
    n = len(vec)
    assert (p-1)%n==0 and n & (n-1)==0
    a = vec[permutation(n)]%p
    half = 1
    while half<n:
        pairs = a.reshape(-1,2*half)
        left = pairs[:,:half].copy()
        right = pairs[:,half:]*roots(p,half,inverse)%p
        pairs[:,:half] = (left+right)%p
        pairs[:,half:] = (left-right)%p
        half *= 2
    return a*pow(n,-1,p)%p if inverse else a


def product(x,y):
    p,q,r = PRIMES
    assert int(x.sum())<=SCALE and int(y.sum())<=SCALE and SCALE**2<p*q*r
    size = len(x)+len(y)-1
    if size<256:
        return (np.convolve(x.astype(object),y.astype(object))//SCALE).astype(np.int64)
    n = 1<<(size-1).bit_length()
    out = []
    for prime in PRIMES:
        a = transform(np.pad(x,(0,n-len(x))),prime)
        b = a if x is y else transform(np.pad(y,(0,n-len(y))),prime)
        out.append(transform(a*b%prime,prime,True)[:size])
    u,v,z = out
    first = u+p*((v-u)*pow(p,-1,q)%q)
    last = (z-first%r)*pow(p*q,-1,r)%r
    # first+p*q*last can exceed int64. Divide exactly in Python integers.
    return ((first.astype(object)+(p*q)*last.astype(object))//SCALE).astype(np.int64)


def multiply(left,right):
    i,x = left
    j,y = right
    z = product(x,y)
    nz = np.flatnonzero(z)
    return i+j+int(nz[0]),z[nz[0]:nz[-1]+1].copy()


def tail(weights,cut):
    law = (0,weights)
    acc = None
    n = N
    while n:
        if n & 1:
            acc = law if acc is None else multiply(acc,law)
        n //= 2
        if n:
            law = multiply(law,law)
    offset, mass = acc
    lo = int(mass[max(0,cut-offset):].sum())
    return F(lo,SCALE), F(lo+SCALE-int(mass.sum()),SCALE)


def old_lattice(rule,rho):
    w = F(2,43)
    f = w/(1+2*w)
    e,ee = point_box((DELTA,DELTA),1,54)[1]
    e -= rho/2
    moms = [(c+b,r) for (c,r),b in zip(point_box((DELTA,DELTA),1,72),(F('.005'),rho/2,0))]
    prob = [(f*(1+s*e)/2,f*ee/2) for s in (-1,1)]
    prob += [((1-f)*(1+sum(int(v)*c for v,(c,r) in zip(row,moms)))/4,
              (1-f)*sum(r for c,r in moms)/4) for row in PHI]
    # The previous normalized score takes values +/-1 and +/-41/45.
    late = [((int(row[0])+w*int(row[1]))/(1+w)+1)*45/2 for row in PHI]
    assert all(v.denominator==1 for v in late)
    scores = [45,0,*map(int,late)]
    cut = ceil((1+F(rule['cutsPico'][0],UNIT))*45*N/2)
    exit_probability = exp_minus_upper(N*((1-f)*(F(rule['edgesPico'][1],UNIT)-sum(moms[1])))**2/2)
    assert F(rule['edgesPico'][1],UNIT)>sum(moms[1])
    intervals = []
    for cdf_upper in (True,False):
        weights = np.zeros(46,dtype=np.int64)
        prev = 0
        for s in sorted(set(scores)):
            left = [(m,r) for (m,r),v in zip(prob,scores) if v<=s]
            right = [(m,r) for (m,r),v in zip(prob,scores) if v>s]
            if cdf_upper:
                p = min(sum(m+r for m,r in left),1-sum(m-r for m,r in right))
                cum = ceil(SCALE*p)
            else:
                p = max(sum(m-r for m,r in left),1-sum(m+r for m,r in right))
                cum = floor(SCALE*p)
            assert prev<=cum<=SCALE
            weights[s],prev = cum-prev,cum
        assert weights.sum()==SCALE
        intervals.append(tail(weights,cut))
    return dict(riskPico=[floor(UNIT*(intervals[0][0]-exit_probability)),
                          ceil(UNIT*(intervals[1][1]+exit_probability))],
                missingMassUpperPico=max(ceil(UNIT*(u-l)) for l,u in intervals),
                binExitUpperPico=ceil(UNIT*exit_probability))


def check_transform():
    for p in PRIMES:
        assert all(p%d for d in range(2,isqrt(p)+1))
        assert pow(3,(p-1)//2,p)==p-1 and (p-1)%2**21==0
    rng = np.random.default_rng(261)
    for n,m in ((40,31),(225,197),(512,8),(1500,111)):
        a = rng.integers(1,1000,n)
        b = rng.integers(1,1000,m)
        a *= SCALE//int(a.sum())
        b *= SCALE//int(b.sum())
        for y in (a,b):
            direct = np.convolve(a.astype(object),y.astype(object))//SCALE
            assert np.array_equal(product(a,y),direct)
