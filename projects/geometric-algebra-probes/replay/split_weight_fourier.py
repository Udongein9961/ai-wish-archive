"""Uniform normal CDF error for the centered conditional sum of two sign lattices."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil,floor
import numpy as np

from finite_readout import UNIT,root_down,binomial_risk
from offset_limits import exp_minus_upper


@lru_cache(None)
def route_mass(n,lo,hi,route):
    if lo==hi:
        return np.array([10**11],dtype=np.int64),0
    mode = floor((n+1)*route)
    assert lo<mode<hi
    low = [0]*(hi-lo+1)
    high = low.copy()
    low[mode-lo] = high[mode-lo] = 10**32
    x,y = route.numerator,route.denominator-route.numerator
    for step in (-1,1):
        i = mode
        while lo<=i+step<=hi:
            a,b = (i*y,(n-i+1)*x) if step<0 else ((n-i)*x,(i+1)*y)
            low[i+step-lo] = low[i-lo]*a//b
            high[i+step-lo] = -(-high[i-lo]*a//b)
            i+=step
    den = sum(low)
    weights = np.array([-(-v*10**11//den) for v in high],dtype=np.int64)
    tail = binomial_risk(n,route,lo)[1]+binomial_risk(n,1-route,n-hi)[1]
    return weights,ceil(UNIT*tail)


@lru_cache(None)
def fourier_error(e,n,lo,hi,route,late_mean,early_mean,vl,vh):
    pi_lo,pi_hi = F(314,100),F(22,7)
    ne,nl = lo,n-hi
    dl,de = F(1,nl),e/ne
    sd_l = root_down(vl)
    sd_h = root_down(vh)+F(1,UNIT)
    assert 12*max(dl,de)/sd_l<F('.02') and max(dl,de)**2/vl<F('.001')
    # Taylor comparison for each factor; all other factors contribute exp(-.48*t^2).
    third = 2*(nl*late_mean*dl**3+ne*early_mean*de**3)
    fourth = sum(n*d**4*((1+m)**2/24+F(1,8)) for n,d,m in
                 ((nl,dl,late_mean),(ne,de,early_mean)))
    low_freq = F(14,10)*third/(6*vl*sd_l)+F(22,10)*fourth/vl**2
    rate = 2*nl*(1-late_mean**2)
    x0 = 12/(pi_hi*(n-lo)*sd_h)
    assert x0<F(1,2)
    medium = exp_minus_upper(rate*x0*x0)/(2*x0)
    # The normal characteristic function beyond standardized frequency 12.
    gaussian_tail = exp_minus_upper(F(40))/144
    step = F(1,200)
    rmax = e*(n-lo)/lo
    cells = 256
    decay = [exp_minus_upper(F(i)) for i in range(41)]
    peak_area = root_down(pi_hi/rate)+F(1,UNIT)
    early_rate = 2*ne*(1-early_mean**2)
    exponent = floor(rate*early_rate/(rate+early_rate*rmax**2))
    assert rmax*step<F('.01') and exponent*F('.48')**2>40
    weights,tail = route_mass(n,lo,hi,route)
    assert int(weights.sum())*10000001<2**63
    counts = np.arange(lo,hi+1)
    numer,denom = e.numerator*(n-counts),e.denominator*counts
    lookup = np.array([ceil(10**7*x) for x in decay])
    high = F(0)
    for k in range(1,cells+1):
        rem = (k*numer)%denom
        dist = 10**6*np.minimum(rem,denom-rem)//denom
        # Completing the square integrates both Gaussian peaks at once.
        power = np.minimum(40,exponent*dist**2//10**12)
        average = F(int(weights@lookup[power]),10**18)
        high += peak_area*average/(k-step)
    high += 2*cells*decay[min(40,floor(rate*step**2))]
    tmin = pi_lo*nl*sd_l*(cells+F(1,2))
    remainder = 24*F(2,5)/(pi_lo*tmin)
    error = 2*(low_freq+medium+gaussian_tail+high)/pi_lo+remainder
    return dict(errorPico=ceil(error*UNIT),routeTailUpperPico=tail,lowFrequencyPico=ceil(2*low_freq*UNIT/pi_lo),
                resonancePico=ceil(2*high*UNIT/pi_lo),remainderPico=ceil(remainder*UNIT))
