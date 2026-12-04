"""Uniform field-area certificates and optimal simple-pair risk at one duration."""
import argparse
from fractions import Fraction as F
import json
from math import ceil, floor, factorial, isqrt
from pathlib import Path

import numpy as np
from continuous_profile import Cover, S, BIAS
from reference_experiment import full_means, point_box
from finite_readout import PHI, UNIT, binomial_risk


N = 10**6
OUT = Path(__file__).with_name('offset-limits-results.json')


def exp_minus_upper(x):
    return 1 / sum(x**j / factorial(j) for j in range(64))


def field_area(delta, depth=4):
    cover = Cover(delta, [72], depth)
    level = cover.levels[-1][:,:,0]
    lo, hi = level[...,0]-BIAS, level[...,1]+BIAS
    # Agrawal's MGF bound with s=1-3/B. Hoeffding on adverse J and either A tail.
    B = F('10.6')
    joint, short = F('.0027'), F('.0045')
    risk = ((B/3)**3 * exp_minus_upper(B-3)
            + exp_minus_upper(N*joint**2/2) + 2*exp_minus_upper(N*short**2/2))
    assert risk < F('.05')
    rad = isqrt(ceil(2*(B+F('.17'))*S*S/N))+1
    jpad, apad = ceil(S*joint)+rad, ceil(S*short)+rad
    sub = [(0,0)]
    for _ in range(depth):
        sub = [(2*x+u,2*y+v) for x,y in sub for u in (0,1) for v in (0,1)]
    weights, radii = [], []
    for i in range(ceil(8*delta)):
        for j in range(i+1):
            x0,y0 = F(i,8),F(j,8)
            dx = min(F(1,8),delta-x0)/2**depth
            dy = min(F(1,8),delta-y0)/2**depth
            for x,y in sub:
                weights.append(dx*dy*(1 if i==j else 2))
                radii.append(max(x0+x*dx,y0+y*dy))
    assert len(weights)==len(level) and sum(weights)==delta**2
    masks = []
    for h in (0,1):
        # Cells close in A must all be separated in J, in its adverse direction.
        other = 1-h
        ok = []
        for lower,upper in zip(lo[:,h],hi[:,h]):
            close = (lo[:,other,1]<=upper[1]+apad) & (hi[:,other,1]>=lower[1]-apad)
            missed = (hi[:,other,0]>=lower[0]-jpad if h==0
                      else lo[:,other,0]<=upper[0]+jpad)
            ok.append(not np.any(close & missed))
        masks.append(ok)
    areas = []
    for mask in (*masks,[a and b for a,b in zip(*masks)]):
        area = sum(w for w,ok in zip(weights,mask) if ok)
        core = min((r for r,ok in zip(radii,mask) if not ok), default=delta)
        areas.append(dict(fraction=str(area/delta**2), certifiedCells=sum(mask),
                          centeredHalfWidth=str(core)))
    return dict(delta=str(delta), depth=depth, cells=len(level), riskUpperPico=ceil(risk*UNIT),
                jointGapUnits=jpad, shortGapUnits=apad, areas=areas)


def simple_laws(delta, negative_field):
    fields = [(delta,F(0)),(negative_field,negative_field)]
    boxes = [point_box(p,h,72) for h,p in enumerate(fields)]
    laws = []
    checks = 0
    for h,box in enumerate(boxes):
        wanted = [(a+b)/2 for (a,_),(b,_) in zip(*boxes)]
        # Use the free long-leaf drift to reduce the residual in the log likelihood.
        wanted[2] += (1 if h==0 else -1)*F(4,100000)
        moments = []
        spec = full_means(fields[h],np.array([2.25]))[h,0]
        for target,(mid,err),ref in zip(wanted,box,spec):
            low = ceil(10**9*(mid+err-F('.005')))
            high = floor(10**9*(mid-err+F('.005')))
            m = F(min(high,max(low,round(target*10**9))),10**9)
            assert abs(m-mid)+err <= F('.005')
            assert abs(float(mid)-ref)<=float(err)+1e-12
            moments.append(m)
            checks += 1
        law = [(1+sum(int(c)*v for c,v in zip(row,moments)))/4 for row in PHI]
        assert sum(law)==1 and min(law)>0
        laws.append(law)
    return fields,laws,checks


def sqrt_bounds(x):
    k = isqrt(floor(x*10**30))
    return F(k,10**15), F(k+1,10**15)


def log_ratio_bounds(laws):
    # Quantize each log ratio outward. The signed series remainder is bounded
    # absolutely by its first omitted power divided by 1-z**2.
    logs = []
    scale = 10**17
    for p,q in zip(*laws):
        z = (p-q)/(p+q)
        v = 2*sum(z**(2*i+1)/(2*i+1) for i in range(5))
        err = 2*abs(z)**11/(11*(1-z*z))
        logs.append((F(floor((v-err)*scale),scale),F(ceil((v+err)*scale),scale)))
    return logs


def likelihood_error_lower(laws):
    logs = log_ratio_bounds(laws)
    lower = []
    for h,law in enumerate(laws):
        # Orient the score so a strictly negative sum is an error for each class.
        oriented = logs if h==0 else [(-b,-a) for a,b in logs]
        mlo,mhi = [sum(p*v[i] for p,v in zip(law,oriented)) for i in (0,1)]
        assert mlo>0
        var = sum(p*(max(F(0),a-mhi,mlo-b))**2 for p,(a,b) in zip(law,oriented))
        sd = sqrt_bounds(var)[0]
        rho = sum(p*max(abs(a-mhi),abs(b-mlo))**3 for p,(a,b) in zip(law,oriented))
        z = F(ceil(10**8 * 1000*mhi/sd),10**8)
        assert 0<z<2
        # Even truncation index gives an upper bound on the integral of exp(-t²/2).
        v = sum((-1)**i*z**(2*i+1)/(2**i*factorial(i)*(2*i+1)) for i in range(19))
        normal_lo = F(1,2)-F(398942281,10**9)*v
        be = F(48,100)*rho/(1000*sd**3)
        lower.append(floor((normal_lo-be)*UNIT))
    return lower


def optimal_pair(delta, negative_field):
    fields,laws,checks = simple_laws(delta,negative_field)
    lower = likelihood_error_lower(laws)
    return dict(delta=str(delta), fields=[[str(v) for v in p] for p in fields],
                laws=[[str(v) for v in p] for p in laws], spectralChecks=checks,
                optimalClassErrorLowerPico=lower, minimaxLowerPico=sum(lower)//2)


def check_oracle():
    # Splitting each binary outcome with an independent fair coin leaves its
    # exact likelihood decision unchanged. Count strict errors, excluding ties.
    p = F('.500835')
    laws = [[x/2,x/2,(1-x)/2,(1-x)/2] for x in (p,1-p)]
    lower = likelihood_error_lower(laws)
    exact = binomial_risk(N,p,N//2)
    assert all(exact[1]-F('0.0006')<F(k,UNIT)<=exact[0] for k in lower)
    return dict(lowerPico=lower,exactStrictPico=[floor(exact[0]*UNIT),ceil(exact[1]*UNIT)])


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--verify',action='store_true')
    args = cli.parse_args()
    result = dict(area=field_area(F('.866')),exactCheck=check_oracle(),
                  pairs=[optimal_pair(d,y) for d,y in [(F('.868'),F('.856')),
                        (F('.86835'),F('.858')),(F('.8685'),F('.859')),(F('.869'),F('.862'))]])
    assert result['pairs'][1]['minimaxLowerPico']>UNIT//20
    print(result,flush=True)
    if args.verify:
        assert result==json.loads(OUT.read_text())
    else:
        OUT.write_text(json.dumps(result,indent=2)+'\n')
