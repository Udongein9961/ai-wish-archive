"""Uniform interpolation error when only the calibrated long-leaf mean is varied."""
from fractions import Fraction as F
from math import ceil

from discrete_mixture import margins
from long_leaf_oracle import PHI,sqrt_interval
from split_weight_certificate import NL,UNIT


def with_long(law,value):
    early,late = law
    j,y = [sum(p*int(row[c]) for p,row in zip(late,PHI)) for c in (0,1)]
    new = [(1+int(x)*j+int(a)*y+int(l)*value)/4 for x,a,l in PHI]
    assert min(new)>0 and sum(new)==1
    return early,new


def interpolation_error(law,low,high,step,n=NL):
    """Outward probability pad for linear interpolation between any two nodes <= step apart."""
    ends = [margins(with_long(law,x)) for x in (low,high)]
    _,p,_,_ = ends[0]
    assert F('.4')<p<F('.6') and n>=10000 and 0<step<=high-low
    cond = [x for row in ends for x in row[2:]]
    bmin = min(x*(1-x) for x in cond)
    vmax = max(cond)
    diff = max(abs(u-v) for _,_,u,v in ends)
    plus = 1/(4*p)
    minus = -1/(4*(1-p))
    var = n*p*(1-p)
    s = var*(plus-minus)**2
    second = 2*vmax**2*s+2*plus**2*diff**2*(var+(n*p)**2)
    c0 = 2*s
    c1 = 2*sqrt_interval(s*second)[1]+2*vmax*s
    c2 = second+vmax*vmax*s
    gamma = 2*(n-4)*bmin/F(22,7)**2
    # Integrate t^d exp(-gamma*t^2)/pi on [0,infinity), for d=1,2,3.
    first = 1/(6*gamma)
    second_diff = 1/(4*F('1.7')*gamma*sqrt_interval(gamma)[0])
    third = 1/(6*gamma*gamma)
    curvature = c0*first+c1*second_diff+c2*third
    # The derivation removes two draws from each sign group. K outside [2,n-2]
    # has probability <= 2 exp(-2n(.4-1/n)^2) < 1e-12 in this domain.
    return dict(curvatureUpperPico=ceil(UNIT*curvature),
                interpolationPadPico=ceil(UNIT*curvature*step**2/8)+1)


def audit_curvature():
    # Directly differentiate the product of Bernoulli generating polynomials
    # and compare every cumulative coefficient with the factored formula.
    import numpy as np
    n,p,u,v = 9,F(49,100),F(51,100),F(48,100)
    a,b = 1/(4*p),-1/(4*(1-p))
    count = 0
    for k in range(2,n-1):
        m = n-k
        density,first,second = ([F(1)],[F(0)],[F(0)])
        residual = [F(1)]
        for i in range(n):
            prob,der = (u,a) if i<k else (v,b)
            factor = [1-prob,prob]
            delta = [-der,der]
            second = np.convolve(second,factor)+2*np.convolve(first,delta)
            first = np.convolve(first,factor)+np.convolve(density,delta)
            density = np.convolve(density,factor)
            if i<k-2 or k<=i<n-2:
                residual = np.convolve(residual,factor)
        x,y = k*a+m*b,k*a*v+m*b*u
        c0 = x*x-k*a*a-m*b*b
        c1 = 2*(x*y-k*a*a*v-m*b*b*u)
        c2 = y*y-k*a*a*v*v-m*b*b*u*u
        rhs = np.convolve(np.convolve(residual,[1,-1]),[c0-c1+c2,c1-2*c2,c2])
        assert list(np.cumsum(second))==[*rhs,F(0)]
        count+=n+1
    return count
