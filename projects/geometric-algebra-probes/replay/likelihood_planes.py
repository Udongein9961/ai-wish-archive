"""Integer affine halfspaces for a fixed-batch likelihood mixture of two alternatives."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil,floor,lcm

import numpy as np

from discrete_mixture import LOG,conditional_errors,log_coeff,margins
from split_weight_certificate import NE,NL,UNIT


@lru_cache(None)
def log_bounds(x):
    """Bounds for log(x) by range reduction to [1,2] and the atanh series."""
    if x<=0:
        raise ValueError("logarithm requires a positive argument")
    if x<1:
        lo,hi = log_bounds(1/x)
        return -hi,-lo
    if x>2:
        a,b = log_bounds(x/2)
        c,d = log_bounds(F(2))
        return a+c,b+d
    z = (x-1)/(x+1)
    terms = 23
    value = 2*sum(z**(2*i+1)/(2*i+1) for i in range(terms))
    return value,value+2*z**(2*terms+1)/((2*terms+1)*(1-z*z))


def entropy_cost(t,weight):
    return sum(v*log_bounds(v/w)[1] for v,w in ((t,weight),(1-t,1-weight)) if v)


def nodes(segments):
    if segments<1:
        raise ValueError("at least one segment required")
    return [F(i*i,i*i+(segments-i)**2) for i in range(segments+1)]


def geometry(laws,segments,weight=F(1,2)):
    if len(laws)!=3 or not 0<weight<1:
        raise ValueError("expected a positive model and two negative models")
    odds = {p[1]*p[3]/(p[0]*p[2]) for _,p in laws}
    if len(odds)!=1:
        raise ValueError("training laws must have common four-atom odds")
    left,right = [log_coeff(laws[0],law) for law in laws[1:]]
    lines = []
    for t in nodes(segments):
        terms = [round(t*x+(1-t)*y) for x,y in zip(left,right)]
        lines.append((terms,ceil(LOG*entropy_cost(t,weight))))
    return lines


def cutoff_function(lines,shift=F(0),ne=NE,nl=NL):
    """Decide negative for j<=cutoff(i,k). shift is an additive log-odds threshold."""
    params = []
    for (c0,ci,c2,ck,cj),penalty in lines:
        # Each rounded log coefficient has error <= 1.5 ticks. At most 3N
        # coefficients contribute. Subtract 5N to keep the test one-sided.
        intercept = ne*c0+nl*c2-penalty-5*(ne+nl)-ceil(LOG*shift)
        if cj>=0 or abs(intercept)+ne*abs(ci)+nl*abs(ck)>=2**62:
            raise ValueError("unsupported likelihood slope or coefficient range")
        params.append((intercept,ci,ck,-cj))
    def cutoff(i,k):
        result = (params[0][0]+params[0][1]*i+params[0][2]*k)//params[0][3]
        for c,a,b,d in params[1:]:
            result = np.maximum(result,(c+a*i+b*k)//d)
        return result
    return cutoff


def risk_intervals(laws,cutoff,stride=40,negative=None):
    params = list(map(margins,laws))
    if negative is None:
        negative = [i>0 for i in range(len(params))]
    if max(p[1] for p in params)-min(p[1] for p in params)>F(1,100):
        return [risk_intervals([law],cutoff,stride,[sign])[0] for law,sign in zip(laws,negative)]
    vals,tails,_ = conditional_errors(params,NE,NL,stride,cutoff,negative=negative)
    return [[floor(UNIT*l),ceil(UNIT*(u+tail))] for (l,u),tail in zip(vals,tails)]


def shared_early_cutoff(lines,shift,early_weight,pivot=20622,*,joint_count_offset=F(0)):
    """Replace all early slopes, anchoring at pivot before the optional intercept adjustment."""
    rate = early_weight*NL/NE
    den = lcm(rate.denominator,joint_count_offset.denominator)
    num,offset = int(rate*den),int(joint_count_offset*den)
    assert 0<=pivot<=NE and (abs(num)*NE+2*den*NL)<2**62
    params = [(NE*a+NL*c-penalty-5*(NE+NL)-ceil(LOG*shift)+b*pivot,d,-e)
              for (a,b,c,d,e),penalty in lines]
    def cutoff(i,k):
        # Large products only on the 1-D late-short axis. Discarding the
        # fractional part before adding an integer leaves the final floor exact.
        k = np.asarray(k,dtype=object)
        fixed = np.maximum.reduce([den*(c+d*k)//s for c,d,s in params])
        return (np.asarray(fixed,dtype=np.int64)+num*(i-pivot)+offset)//den
    return cutoff


def uniform_gap(segments,weight=F(1,2),ne=NE,nl=NL):
    """Conservative uniform upper bound on the log-mixture minus its integer envelope."""
    ts = nodes(segments)
    estimates = []
    for l,h in zip(ts,ts[1:]):
        mid = (l+h)/2
        for t in (l,h):
            # D(t||s) is monotone away from s=t. Using the nearest node
            # gives its maximum on this half interval at the arithmetic midpoint.
            estimates.append(sum(p*log_bounds(p/q)[1] for p,q in
                                 ((t,mid),(1-t,1-mid)) if p))
    # The outward entropy bound and integer roundoff of its ceiling cost <= 2 ticks here.
    assert all(sum(p*(log_bounds(p/q)[1]-log_bounds(p/q)[0])
                   for p,q in ((t,weight),(1-t,1-weight)) if p)*LOG<1 for t in ts)
    return max(estimates)+F(10*(ne+nl)+2,LOG)


def oracle_interval(laws,segments,weight,stride=40):
    """Equal sign priors. Turn the finite-plane rule's risk into a Bayes overlap interval."""
    from long_leaf_oracle import exp_interval,sqrt_interval
    lines = geometry(laws,segments,weight)
    risk = risk_intervals(laws,cutoff_function(lines),stride)
    average = [(risk[0][i]+weight*risk[1][i]+(1-weight)*risk[2][i])/2 for i in (0,1)]
    # If the decisions differ then 0<=log(Q/P)<=gap. Its derivative in j is
    # a convex average of the two true negative slopes. Bound the number of
    # possibly affected atoms for each pair (early+, late short+).
    gap = F(ceil(10**12*uniform_gap(segments,weight)),10**12)
    slope = F(min(-c[4]-1 for c,_ in (lines[0],lines[-1])),LOG)
    assert slope>0
    count = 1+floor(gap/slope)
    u,v = margins(laws[0])[2:]
    pq = min(u*(1-u),v*(1-v))
    atom = 1/sqrt_interval(F(8*NL)*pq/F(22,7))[0]
    regret = (exp_interval(gap)[1]-1)*min(1,count*atom)/2
    return dict(riskPico=[floor(average[0]-UNIT*regret),ceil(average[1])],
                ruleRisksPico=risk,regretUpperPico=ceil(UNIT*regret),gapUpperPico=int(UNIT*gap),
                bandAtoms=count,segments=segments,weight=str(weight))
