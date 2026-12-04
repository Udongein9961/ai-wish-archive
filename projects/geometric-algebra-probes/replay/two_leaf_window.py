"""Rational time-window certificates for a unit square with two static leaves."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, comb, factorial, floor

import numpy as np

UNITS=10**12
ALPHA=F(24,25)**4
T=F(9,4)


@lru_cache(None)
def arc_controls(bond,horizon,pieces):
    """Integer Bernstein centers and a uniform radius for C_2 - C_0, g=1."""
    bond,horizon=F(bond),F(horizon)
    if horizon<0 or pieces<1 or pieces&(pieces-1):
        raise ValueError('use a nonnegative time window and power-of-two subdivision')
    p,q=bond.numerator,bond.denominator
    arg=2*(3+abs(bond))*horizon
    degree=2
    while 2*arg**(degree+1)*UNITS>factorial(degree+1):
        degree+=2
    moments=[]
    for h in (2,0):
        row=[1,4*p*p]
        for _ in range(2,degree//2+1):
            row.append(4*(q*q*(1+h*h)+p*p)*row[-1]-16*h*h*p*p*q*q*row[-2])
        moments.append(row)
    scale=q*horizon.denominator
    den=factorial(degree)*scale**degree
    terms=[(m-k)*(-1)**i*factorial(degree-2*i)*horizon.numerator**(2*i)*
           scale**(degree-2*i)*UNITS for i,(m,k) in enumerate(zip(*moments))]
    controls=[(sum(comb(j,2*i)*terms[i] for i in range(j//2+1))+den//2)//den
              for j in range(degree+1)]
    dtype=np.int64 if max(map(abs,controls))<2**61 else object
    cells=np.array([controls],dtype=dtype)
    error=2
    while len(cells)<pieces:
        split=np.empty((2*len(cells),degree+1),dtype=dtype)
        level=cells
        for j in range(degree+1):
            split[::2,j]=level[:,0]
            split[1::2,degree-j]=level[:,-1]
            if j<degree:
                level=(level[:,:-1]+level[:,1:])//2
        cells=split
        error+=degree
    # Store Python integers for exact products beyond the int64 range.
    upper=[int(v)+error for v in abs(cells).max(axis=1)]
    ends=[int(v) for v in cells[:,0]]+[int(cells[-1,-1])]
    return upper,ends,error


def window(a,b,horizon=T,pieces=128):
    ua,ea,ra=arc_controls(F(a),F(horizon),pieces)
    ub,eb,rb=arc_controls(F(b),F(horizon),pieces)
    factor=ALPHA/(2*UNITS)
    node=[max(0,abs(x)-ra)*max(0,abs(y)-rb) for x,y in zip(ea,eb)]
    tick=max(range(len(node)),key=node.__getitem__)
    # Units of both returned bounds are 10^-12 of the attenuated full-model gap.
    return dict(lower=floor(factor*node[tick]),upper=ceil(factor*max(x*y for x,y in zip(ua,ub))),
                time=str(F(horizon)*tick/pieces),pieces=pieces,
                independentPeakProductLower=floor(factor*max(0,max(map(abs,ea))-ra)*
                                                  max(0,max(map(abs,eb))-rb)))


def diagonal_crossing():
    low,high=F(9860,65536),F(9861,65536)
    threshold=UNITS//100
    def upper(x):
        return window(x,x)['upper'] if x else 0
    slabs=[]
    def cover(a,b,ua,ub,depth=0):
        cap=max(ua,ub)+ceil(UNITS*4*ALPHA*T**2*(b-a)**2)
        if cap<threshold:
            slabs.append([str(a),str(b),cap])
            return
        if max(ua,ub)>=threshold or depth>22:
            raise ArithmeticError('unresolved parameter interval')
        base=1
        while F(floor(a*base)+1,base)>=b:
            base*=2
        mid=F(floor(a*base)+1,base)
        um=upper(mid)
        cover(a,mid,ua,um,depth+1)
        cover(mid,b,um,ub,depth+1)
    cover(F(0),low,0,upper(low))
    witness=window(high,high)
    assert witness['lower']>threshold
    return dict(ends=[str(low),str(high)],slabs=slabs,witness=witness)


def time_crossing(a,b):
    low,high=F(0),T
    last=window(a,b,high)
    assert last['lower']>UNITS//100
    for _ in range(18):
        mid=(low+high)/2
        trial=window(a,b,mid,32)
        if trial['upper']<UNITS//100:
            low=mid
        elif trial['lower']>UNITS//100:
            high,last=mid,trial
        else:
            raise ArithmeticError('unresolved time interval')
    return dict(ends=[str(low),str(high)],prefixUpper=window(a,b,low,32)['upper'],witness=last)
