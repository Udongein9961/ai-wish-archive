"""Finite-sample oracle risks, conditional on the parity count or on a fixed schedule."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, isqrt

from finite_readout import UNIT
from offset_limits import exp_minus_upper, log_ratio_bounds


D = 2048
LOG = 10**17


def up(a,b):
    return -(-a//b)


@lru_cache(None)
def normal_table():
    """Outward normal CDF on [0,6] by trapezoids and an integer density recurrence."""
    scale = 10**30
    def step(x):
        return (floor(scale*(1-x+x*x/2-x**3/6)),ceil(scale*(1-x+x*x/2)))
    decay = step(F(1,D*D))
    rl,rh = step(F(1,2*D*D))
    fl,fh = 398942280*(scale//10**9),398942281*(scale//10**9)
    low=high=0
    table=[(UNIT//2,UNIT//2)]
    for k in range(1,6*D+1):
        nl,nh = fl*rl//scale,up(fh*rh,scale)
        low,high = low+fl+nl,high+fh+nh
        # |normal density''| < 1. Composite trapezoid error <= k/(12 D^3).
        pad = up(k*UNIT,12*D**3)
        table.append((UNIT//2+low*UNIT//(2*D*scale)-pad,
                      min(UNIT,UNIT//2+up(high*UNIT,2*D*scale)+pad)))
        fl,fh = nl,nh
        rl,rh = rl*decay[0]//scale,up(rh*decay[1],scale)
    return table


def cdf(j):
    table=normal_table()
    if abs(j)>=len(table):
        lo,hi=table[-1][0],UNIT
    else:
        lo,hi=table[abs(j)]
    return (lo,hi) if j>=0 else (UNIT-hi,UNIT-lo)


def mean_variance(law,logs):
    """Mean, variance, third absolute centered moment, all in fixed log units."""
    mlo,mhi = [sum(p*ab[i] for p,ab in zip(law,logs)) for i in (0,1)]
    near = [max(0,a-mhi,mlo-b) for a,b in logs]
    far = [max(abs(a-mhi),abs(b-mlo)) for a,b in logs]
    return (floor(mlo),ceil(mhi),floor(sum(p*v*v for p,v in zip(law,near))),
            ceil(sum(p*v*v for p,v in zip(law,far))),ceil(sum(p*v**3 for p,v in zip(law,far))))


def signed_logs(laws,h):
    intervals = [(floor(a*LOG),ceil(b*LOG)) for a,b in log_ratio_bounds(laws)]
    return intervals if h==0 else [(-b,-a) for a,b in intervals]


def normal_risk(moments,constant):
    ml,mh,vl,vh,rho=moments
    sl,sh=isqrt(vl),isqrt(vh)+1
    assert sl>0
    left=min(-mh*D//sl,-mh*D//sh)
    right=max(up(-ml*D,sl),up(-ml*D,sh))
    error=up(constant*rho*UNIT,10000*vl*sl)
    return max(0,cdf(left)[0]-error),min(UNIT,cdf(right)[1]+error)


def schedule_risk(schedule):
    risks=[]
    for h in (0,1):
        total=[0]*5
        for n,laws in schedule:
            row=mean_variance(laws[h],signed_logs(laws,h))
            total=[a+n*b for a,b in zip(total,row)]
        risks.append(normal_risk(total,5606))
    return risks


def binomial_average(n,p,risk):
    """Average outward intervals over an exact binomial via scaled mass ratios."""
    a,b=p.numerator,p.denominator-p.numerator
    mode=(n+1)*a//(a+b)
    scale=10**30
    dl=dh=scale
    el,eh=[scale*v for v in risk(mode)]
    for step in (-1,1):
        k=mode
        lo=hi=scale
        while 0<=k+step<=n:
            u,v=(k*b,(n-k+1)*a) if step<0 else ((n-k)*a,(k+1)*b)
            if hi<10**6 and u<v:
                tail=up(hi*u,v-u)
                dh+=tail
                eh+=tail*UNIT
                break
            k+=step
            lo,hi=lo*u//v,up(hi*u,v)
            low,high=risk(k)
            dl,dh=dl+lo,dh+hi
            el,eh=el+lo*low,eh+hi*high
    return el//dh,min(UNIT,up(eh,dl))


def conditional_risk(laws,n=10**6):
    """Given K parity matches, log LR is the sum of two independent binomial scores."""
    tiny=ceil(UNIT*exp_minus_upper(F(16)))
    risks=[]
    for h,law in enumerate(laws):
        logs=signed_logs(laws,h)
        strata=[]
        for first,second in ((0,3),(1,2)):
            p=law[first]/(law[first]+law[second])
            ab=[logs[first],logs[second]]
            span=max(b for a,b in ab)-min(a for a,b in ab)
            strata.append((*mean_variance([p,1-p],ab),span*span))
        def risk(k):
            ml,mh,vl,vh,rho,width=[k*x+(n-k)*y for x,y in zip(*strata)]
            if ml>0 and ml*ml>=8*width:
                return 0,tiny
            if mh<0 and mh*mh>=8*width:
                return UNIT-tiny,UNIT
            if not vl:
                return 0,UNIT
            return normal_risk((ml,mh,vl,vh,rho),5606)
        risks.append(binomial_average(n,law[0]+law[3],risk))
    return risks
