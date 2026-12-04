"""Exact likelihood factorization and Hellinger-tilted finite-budget oracle bounds."""
from fractions import Fraction as F
from math import ceil, factorial, floor, isqrt
from itertools import product

import numpy as np

from finite_readout import PHI,UNIT
from long_leaf_score import B,DELTA,N,ROUTE
from offset_limits import log_ratio_bounds
from reference_experiment import full_means,point_box
from reference_readout import tiles


S = 10**17
ODDS = F(109,100)


def enclose(x):
    return F(floor(x*S),S),F(ceil(x*S),S)


def sqrt_interval(x):
    v = isqrt(floor(x*S*S))
    return F(v,S),F(v+1,S)


def exp_interval(x):
    assert 0<=x<=8
    low = sum(x**k/factorial(k) for k in range(32))
    return enclose(low)[0],enclose(low+x**32/factorial(32)/(1-x/33))[1]


def gaussian_tail(z):
    assert 0<=z<=3
    term = total = z
    for k in range(1,25):
        term *= -z*z*F(2*k-1,2*k*(2*k+1))
        total += term
    lower_int = total-term*z*z*F(49,50*51)
    return (F(1,2)-F(398942280402,UNIT)*total,
            F(1,2)-F(398942280401,UNIT)*lower_int)


def nominal(fields,h):
    d = full_means(fields,np.array([54,72])/32)[h]
    return np.r_[d[0,1],d[1]]


def odds_band():
    net,pad = tiles(DELTA,72)
    box = [(F(int(net[:,:,j].min())-int(pad[j]),UNIT),
            F(int(net[:,:,j].max())+int(pad[j]),UNIT)) for j in range(3)]
    (jl,jh),(al,ah),(ll,lh) = box
    j,a = (jl-B,jh+B),(al-B,ah+B)
    ja = [x*y for x in j for y in a]
    assert max(map(abs,j))+max(map(abs,a))+max(abs(ll-B),abs(lh+B))<1
    # R=1+4(l-ja)/[(1-l)^2-(j-a)^2]. All comparisons use outward bounds.
    def odds_upper(l):
        den = (1-l)**2-max(abs(x-y) for x in j for y in a)**2
        assert den>0 and l-max(ja)>0
        return 1+4*(l-min(ja))/den
    def odds_lower(l):
        assert l-max(ja)>0
        return 1+4*(l-max(ja))/(1-l)**2
    low,high = odds_upper(lh-B),odds_lower(ll+B)
    assert low<ODDS<high
    return dict(nominalBoxesPico=[[int(l*UNIT),int(u*UNIT)] for l,u in box],
                commonOddsIntervalPico=[ceil(low*UNIT),floor(high*UNIT)],odds=str(ODDS))


def tilt(base,target):
    feat = (PHI[:,:2]+1)//2
    coef = np.zeros(2)
    for _ in range(5):
        p = np.array(base,dtype=float)*np.exp(feat@coef)
        p /= p.sum()
        mean = p@feat
        cov = ((feat-mean).T*p)@(feat-mean)
        coef += np.linalg.solve(cov,(1+np.array(target))/2-mean)
    u,v = [F(round(float(x)*10**10),10**10) for x in np.exp(coef)]
    weights = [x*u**int(j)*v**int(a) for x,(j,a) in zip(base,feat)]
    norm = sum(weights)
    return [x/norm for x in weights],(u,v,norm)


def make_pair(rho,negative_field,short_diff):
    fields = [(DELTA,0),(negative_field,negative_field)]
    centers = np.array([nominal(pt,h) for h,pt in enumerate(fields)])
    avg = centers.mean(axis=0)
    delta = centers[0]-centers[1]
    # These floats propose rational laws. Membership and risk use exact arithmetic.
    delta[1] -= 2*(float(B)-3e-7)
    original = delta[2]
    delta[2] = max(float(short_diff),original-2*(float(B)-3e-7))
    delta[0] += delta[2]-original+2*(float(rho)-5e-7)
    targets = np.array([avg+delta/2,avg-delta/2])
    rational = lambda x:F(round(float(x)*10**10),10**10)
    early = [[(1+s*rational(x[0]))/2 for s in (-1,1)] for x in targets]
    # Tilt q by two sufficient statistics. Newton's method only selects parameters.
    feat = (PHI[:,:2]+1)//2
    base = [ODDS if j and a else F(1) for j,a in feat]
    q,_ = tilt(base,targets[1,1:3])
    p,(u,v,norm) = tilt(q,targets[0,1:3])
    late = [p,q]
    for law in late:
        # PHI rows have (joint+,short+),(joint-,short-) at indices 3,1.
        assert law[3]*law[1]==ODDS*law[0]*law[2]
    max_bias = max_drift = F(0)
    for h,pt in enumerate(fields):
        assert all(min(law)>0 and sum(law)==1 for law in (early[h],late[h]))
        bx = [point_box(pt,h,54)[1],*point_box(pt,h,72)]
        actual = [2*early[h][1]-1,*list(np.array(late[h])@PHI)]
        for x,(mid,err),ref in zip(actual,bx,centers[h]):
            assert abs(ref-float(mid))<=float(err)+1e-11
            max_bias = max(max_bias,abs(x-mid)+err)
        max_drift = max(max_drift,abs(actual[2]-bx[2][0]-actual[0]+bx[0][0])+bx[2][1]+bx[0][1])
    assert max_bias<=B and max_drift<=rho,(float(max_bias),float(max_drift))
    assert all(x/y==u**int(j)*v**int(a)/norm for x,y,(j,a) in zip(*late,feat))
    return early,late,dict(negativeField=str(negative_field),early=[[str(x) for x in law] for law in early],
                           late=[[str(x) for x in law] for law in late],tilt=list(map(str,(u,v,norm))),
                           biasUpperPico=ceil(UNIT*max_bias),driftUpperPico=ceil(UNIT*max_drift))


def tilted_moments(laws):
    weights = [sqrt_interval(p*q) for p,q in zip(*laws)]
    hl,hu = map(sum,zip(*weights))
    probs = [(l/hu,u/hl) for l,u in weights]
    logs = log_ratio_bounds(laws)
    def extrema(prob,term):
        ends = [p*x for p in prob for x in term]
        return min(ends),max(ends)
    ml,mu = map(sum,zip(*(extrema(p,x) for p,x in zip(probs,logs))))
    near = [max(0,l-mu,ml-u) for l,u in logs]
    far = [max(abs(l-mu),abs(u-ml)) for l,u in logs]
    vl = sum(l*d*d for (l,u),d in zip(probs,near))
    vu = sum(u*d*d for (l,u),d in zip(probs,far))
    third = sum(u*d**3 for (l,u),d in zip(probs,far))
    return hl,hu,enclose(max(abs(ml),abs(mu)))[1],enclose(vl)[0],enclose(vu)[1],enclose(third)[1]


def bayes_interval(experiments):
    """Uniform over every predetermined schedule drawn from these experiments."""
    rows = list(map(tilted_moments,experiments))
    hl,hu = min(r[0] for r in rows),max(r[1] for r in rows)
    shift = N*max(r[2] for r in rows)
    vl,vu = N*min(r[3] for r in rows),N*max(r[4] for r in rows)
    sd_l,sd_u = sqrt_interval(vl)[0],sqrt_interval(vu)[1]
    be = F(5606,10000)*N*max(r[5] for r in rows)/(vl*sd_l)
    # The L1 norm of the second derivative of a normal density is <=2/variance.
    correction = be+shift**2/(2*vl)
    hlo = 1/exp_interval(enclose(N*(1-hl)/hl)[1])[1]
    hhi = 1/exp_interval(enclose(N*(1-hu))[0])[0]
    low = hlo*(exp_interval(vu/8)[0]*gaussian_tail(sd_u/2)[0]-correction)
    high = hhi*(exp_interval(vl/8)[1]*gaussian_tail(sd_l/2)[1]+correction)
    return dict(riskPico=[floor(UNIT*max(0,low)),ceil(UNIT*min(1,high))],
                affinityProductPico=[floor(UNIT*hlo),ceil(UNIT*hhi)],
                tiltedCorrectionUpperPico=ceil(UNIT*correction))


def check_grouping(early,late):
    # Five late records suffice to produce collisions of different long totals.
    bins = {}
    full = F(0)
    for seq in product(range(4),repeat=5):
        p = q = F(1)
        for i in seq:
            p *= late[0][i]
            q *= late[1][i]
        key = tuple(PHI[list(seq),:2].sum(axis=0))
        left,right = bins.get(key,(0,0))
        assert not left or p*right==q*left
        bins[key] = left+p,right+q
        full += min(p,q)
    assert sum(min(p,q) for p,q in bins.values())==full
    return dict(records=4**5,compressedValues=len(bins),bayesRisk=str(full/2))


def oracle(rho,field,a):
    early,late,desc = make_pair(rho,field,a)
    routed = [[ROUTE*p for p in e]+[(1-ROUTE)*p for p in l] for e,l in zip(early,late)]
    desc.update(routed=bayes_interval([routed]),allSchedules=bayes_interval([early,late]),
                exactGrouping=check_grouping(early,late))
    return desc


def search(rhos):
    """Screen the maximum early/late quadratic likelihood separation; verify winners separately."""
    pos = nominal((DELTA,0),0)
    best = {r:(float('inf'),0,0) for r in rhos}
    for tick in range(85000,85901,2):
        field = F(tick,100000)
        neg = nominal((field,field),1)
        e,j,a,_ = (pos+neg)/2
        de,dj,da,_ = pos-neg
        dj -= .0099994
        # Use the exact common odds surface for the average late moments.
        k = float(ODDS)
        low,high = .013,.030
        for _ in range(30):
            l = (low+high)/2
            if (1+l)**2-(j+a)**2 > k*((1-l)**2-(j-a)**2):
                high = l
            else:
                low = l
        vj = 1-j*j
        cov = l-j*a
        va = 1-a*a-cov*cov/vj
        aa = np.arange(max(-100,ceil((da-.0099994)*1e6)),1001)*1e-6
        if not len(aa):
            continue
        for r in rhos:
            ee = de+aa-da+2*(float(r)-5e-7)
            valid = abs(ee-de)<=.0099994
            late = dj*dj/vj+(aa-cov*dj/vj)**2/va
            objective = np.where(valid,np.maximum(ee*ee/(1-e*e),late),np.inf)
            idx = objective.argmin()
            best[r] = min(best[r],(objective[idx],field,F(round(aa[idx]*1e6),10**6)))
    return best
