"""Adverse two-field tests for a constant long-leaf weight in the released hinge."""
from fractions import Fraction as F
from math import ceil, floor

from drift_score import DELTA,N
from finite_readout import PHI,UNIT,root_down
from hinge_readout import B
from offset_limits import exp_minus_upper
from reference_experiment import point_box
from time_risk import D,cdf,normal_risk


W = F(7,125)
ROUTE = F(7,139)
KNOT = F('.03034')
RHO = F('.0088')
CUT = F(12887974287,UNIT)


def point(h,long_bias):
    fields = (DELTA,0) if h==0 else (DELTA,DELTA)
    direction = 2*h-1
    box = point_box(fields,h,72)
    late = [(m+b,e) for (m,e),b in zip(box,(direction*B,direction*RHO/2,long_bias))]
    e,err = point_box(fields,h,54)[1]
    e -= direction*RHO/2
    f,q = ROUTE,1-ROUTE
    prob = [(f*(1+s*e)/2,f*err/2) for s in (-1,1)]
    prob += [(q*(1+sum(int(v)*m for v,(m,r) in zip(row,late)))/4,
              q*sum(r for m,r in late)/4) for row in PHI]
    return prob,late


def scores(gamma):
    return [W/ROUTE,-W/ROUTE,*[(int(j)+W*int(a)+gamma*int(b))/(1-ROUTE)
                                for j,a,b in PHI]]


def moments(law,values):
    mid = sum(p*x for (p,r),x in zip(law,values))
    err = sum(r*abs(x) for (p,r),x in zip(law,values))
    lo,hi = mid-err,mid+err
    vl = sum((p-r)*max(0,lo-x,x-hi)**2 for (p,r),x in zip(law,values))
    vh = sum((p+r)*max(abs(x-lo),abs(x-hi))**2 for (p,r),x in zip(law,values))
    third = sum((p+r)*max(abs(x-lo),abs(x-hi))**3 for (p,r),x in zip(law,values))
    return lo,hi,vl,vh,third


def local_risk(h,gamma,long_bias):
    law,late = point(h,long_bias)
    q = 1-ROUTE
    gaps = [(1-2*h)*(x-CUT)*UNIT for x in scores(gamma)]
    lo,hi,vl,vh,third = moments(law,gaps)
    a,b = normal_risk((floor(N*lo),ceil(N*hi),floor(N*vl),ceil(N*vh),ceil(N*third)),4748)
    distance = KNOT-sum(late[1])
    assert distance>0
    outside = ceil(UNIT*exp_minus_upper(N*(q*distance)**2/2))
    # The hinge can only decrease the chance of predicting plus.
    return [max(0,a-(outside if h else 0)),min(UNIT,b+(0 if h else outside))]


def obstruction():
    # Choose opposite extrema of the long-leaf bias to oppose either sign of gamma.
    branches = []
    for sign in (-1,1):
        data = [point(h,(2*h-1)*sign*B) for h in range(2)]
        raw = [moments(law,scores(F(0))) for law,_ in data]
        d0 = raw[0][1]-raw[1][0]
        lp,ln = (late[2] for _,late in data)
        penalty = -(sign*(lp[0]-ln[0])+lp[1]+ln[1])
        sd = min(root_down(r[2]) for r in raw)
        v_sd = F(103,100) # sd(single long-leaf estimate) <= 1/sqrt(q)
        assert v_sd*v_sd*(1-ROUTE)>1
        assert penalty*sd > d0*v_sd and d0/penalty<F('.36')
        pmin = min(p-r for law,_ in data for p,r in law)
        generic_be = F(4748,10000)/root_down(N*pmin)
        outside = exp_minus_upper(N*((1-ROUTE)*(KNOT-sum(data[1][1][1])))**2/2)
        bounds = []
        for left,right in ((F(0),F('.02')),(F('.02'),F('.36'))):
            # min of the two standardized signed gaps <= standardized difference.
            z = max(F(0),F(1000)*(d0-penalty*left)/(2*(sd-v_sd*left)))
            assert sd>v_sd*right
            base_mu = max(max(abs(a),abs(b)) for a,b,*_ in raw)
            lmax = max(abs(m)+r for _,late in data for m,r in [late[2]])
            max_centered = max(W/ROUTE,(1+W+right)/(1-ROUTE))+base_mu+right*lmax
            be = min(generic_be,F(4748,10000)*max_centered/(1000*(sd-v_sd*right)))
            lower = cdf(-ceil(z*D))[0]-ceil(UNIT*(be+outside))
            bounds.append(lower)
        bounds.append(UNIT//2-ceil(UNIT*(generic_be+outside)))
        assert min(bounds)>UNIT//20
        branches.append(dict(sign=sign,lowerPico=bounds,baseGapUpperPico=ceil(d0*UNIT),
                             gapLossLowerPico=floor(penalty*UNIT),baseSdLowerPico=floor(sd*UNIT),
                             exitUpperPico=ceil(outside*UNIT)))
    return branches
