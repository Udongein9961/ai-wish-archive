"""Reproduce the continuous calibration threshold and its finite-sample checks."""
import argparse
import json
from fractions import Fraction as F
from math import erfc, sqrt
from pathlib import Path

import numpy as np

from drift_experiment import diagonal_check
from hinge_readout import (B, DELTA, N, PHI, UNIT, bias_support, certificate,
                           predict, projection, sampling_bounds)
from reference_experiment import full_means


OUT = Path(__file__).with_name('hinge-results.json')
OLD = Path(__file__).with_name('drift-results.json')


def screen(rho, depth, families):
    """Floating design only. Sort cell intersections to evaluate every knot cheaply."""
    best = []
    knots = np.arange(1800,4201,2)/100000
    for w,t,b in families:
        inc = float(b-t)
        pos, high = [], []
        for s in (t,(t+b)/2,b):
            lo, hi = projection(w,s,depth)
            shift = float(bias_support(w,s,rho))
            pos.append(lo/UNIT-shift)
            high.append(hi/UNIT+shift)
        cross = (high[0]-high[2])/inc
        order = np.argsort(cross)
        idx = np.searchsorted(cross[order],knots)
        left = np.r_[-np.inf,np.maximum.accumulate(high[0][order])]
        right = np.r_[np.maximum.accumulate(high[2][order][::-1])[::-1],-np.inf]
        neg = np.maximum(left[idx],right[idx]+inc*knots)
        cand = []
        for h in (26,28,30,32,34,36,38,40,42,44,46,48):
            band = F(h,10000)
            var, be, _, miss, _ = sampling_bounds(w,t,b,band,w/(1+2*w))
            low = np.minimum(np.minimum(pos[0],pos[1]+inc*(knots-float(band))/2),
                             pos[2]+inc*knots)
            at = (low-neg).argmax()
            z = (low[at]-neg[at])*500/sqrt(float(var))
            score = erfc(z/sqrt(2))/2+float(be+miss/2)
            cand.append((score,w,t,b,F(round(knots[at]*100000),100000),band))
        best.append(min(cand))
    return sorted(best)


def replay(w,t,b,k,band,rho,rule,route,old_rule):
    rng = np.random.default_rng(26086835)
    f = float(route)
    rows = []
    checked = 0
    audits = 0
    vertices = [(-B,-B),(-B,-B+rho),(B-rho,B),(B,B),(B,B-rho),(-B+rho,-B)]
    for fields in ((DELTA,0),(DELTA,DELTA),(0,0),(DELTA*F(7,8),DELTA*F(3,4)),
                   (-DELTA/3,DELTA*F(4,7))):
        d = full_means(fields,np.array([54,72])/32)
        for h in (0,1):
            sign = 2*h-1
            short_early = d[h,0,1]
            J,A,L = d[h,1]
            for a,e in vertices+[(F(0),F(0))]:
                nu = A+float(a)
                mean = J+sign*float(B)+float(w)*(nu-short_early-float(e))
                g = lambda v: float(t)*v+float(b-t)*max(0,v-float(k))
                if h==0:
                    assert mean-(g(nu-float(band))+g(nu+float(band)))/2 >= rule['posLowerPico']/UNIT-1e-12
                else:
                    assert mean-g(nu) <= rule['negUpperPico']/UNIT+1e-12
                audits += 1
            p = (1+short_early-sign*float(rho)/2)/2
            v = d[h,1]+sign*np.array([float(B),float(rho)/2,0])
            law = np.r_[f*(1-p),f*p,(1-f)*(1+PHI@v)/4]
            counts = rng.multinomial(N,law,size=16384)
            ans = predict(counts,w,t,b,k,rule['cutPico'],route)
            for row,answer in zip(counts[:16],ans[:16]):
                fe = route
                a = F(int(row[2:]@PHI[:,1]),N)/(1-fe)
                score = w*F(int(row[0])-int(row[1]),N)/fe + F(int(row[2:]@PHI[:,0]),N)/(1-fe)+w*a
                assert (score>=F(rule['cutPico'],UNIT)+t*a+(b-t)*max(0,a-k)) == answer
                checked += 1
            row = dict(fields=list(map(str,fields)),hypothesis=h,errors=int(sum(ans!=(h==0))))
            if route==F(2,47):
                from drift_score import predict as old_predict
                old = old_predict(counts,F(2,43),old_rule)
                row.update(oldErrors=int(sum(old!=(h==0))),disagree=int(sum(ans!=old)))
            rows.append(row)
    return dict(seed=26086835,trialsPerLaw=16384,meanChecks=audits,countChecks=checked,rows=rows)


def families():
    for wi in range(44,67,2):
        w = F(wi,1000)
        for t in map(F,('-0.012','-0.006','0','0.006')):
            for offset in map(F,('-0.004','0','0.004')):
                yield w,t,w+offset


def run():
    from math import ceil
    from hinge_lattice import check_transform,old_lattice
    from offset_limits import exp_minus_upper

    w,t,b,k,h = map(F,('.056','0','.052','.03034','.0032'))
    params = (w,t,b,k,h)
    depth, segments = 5,4
    old = json.loads(OLD.read_text())
    old_rule = old['boundaryRule']
    def cert(millionths,route):
        return certificate(*params,F(millionths,10**6),depth,route=route,segments=segments)
    def limit(route):
        left,right = 8000,9000
        assert max(cert(left,route)['riskUpperPico'])<=UNIT//20<max(cert(right,route)['riskUpperPico'])
        while right-left>1:
            mid = (right+left)//2
            if max(cert(mid,route)['riskUpperPico'])<=UNIT//20:
                left = mid
            else:
                right = mid
        return dict(route=str(route),driftMillionths=left,rule=cert(left,route),
                    nextGridRiskUpperPico=cert(right,route)['riskUpperPico'])
    old_route = F(2,47)
    matched = limit(w/(1+2*w))
    shared = limit(old_route)
    assert matched['driftMillionths']>=8500
    common = min(8500,shared['driftMillionths'])
    rho = F(common,10**6)
    rule = cert(common,old_route)
    check_transform()
    failure = old_lattice(old_rule,rho)
    assert min(failure['riskPico'])>UNIT//20>=max(rule['riskUpperPico'])
    at_8500 = cert(8500,w/(1+2*w))
    at_8500_old = old_lattice(old_rule,F('.0085')) if common!=8500 else failure
    assert at_8500_old['riskPico'][0]>UNIT//20>=max(at_8500['riskUpperPico'])
    # Below the knot the released matched policy has a constant normalized cut.
    flat = dict(cutsPico=[matched['rule']['cutPico']/(1+2*w)],edgesPico=[-2*UNIT,k*UNIT])
    new_failure = diagonal_check(w,flat,F('.0088'))
    assert new_failure['riskPico'][0]>UNIT//20
    # Keep every single-shot score (up to the common raw normalization)
    # and every route probability of the old table. Only its cutoff changes.
    sw,st,sb,sk,sh = F(2,43),F('-.020'),F('.031'),F('.02918'),F('.0032')
    sr = F('.008445')
    shape_rule = certificate(sw,st,sb,sk,sh,sr,depth,route=old_route,segments=segments)
    shape_old = old_lattice(old_rule,sr)
    assert max(shape_rule['riskUpperPico'])<=UNIT//20<shape_old['riskPico'][0]
    shape_only = dict(weight=str(sw),slopes=list(map(str,(st,sb))),knot=str(sk),
                      proofBand=str(sh),drift=str(sr),route=str(old_route),rule=shape_rule,
                      oldNegativeDiagonal=shape_old,
                      audit=replay(sw,st,sb,sk,sh,sr,shape_rule,old_route,old_rule))
    crude = 2*exp_minus_upper(N*((1-old_route)*h)**2/2)
    naive = rule['riskUpperPico'][0]-rule['positiveCorrectionPico']+ceil(UNIT*crude)+1
    assert naive>UNIT//20
    for slope in (F('-.012'),t,b/2,b,w,w+F('.004')):
        vertices = [(-B,-B),(-B,-B+rho),(B-rho,B),(B,B),(B,B-rho),(-B+rho,-B)]
        assert B+max((w-slope)*a-w*e for a,e in vertices)==bias_support(w,slope,rho)
    return dict(delta=str(DELTA),shots=N,ticks=[54,72],weight=str(w),slopes=[str(t),str(b)],
                knot=str(k),proofBand=str(h),fieldDepth=depth,negativeSegments=segments,
                matched=matched,sharedRoute=shared,thresholdOnly=shape_only,
                oldFeasibleMillionths=old['driftMillionths'],
                matchedComparisonAt8500=dict(new=at_8500,oldNegativeDiagonal=at_8500_old),
                matchedNegativeDiagonalAt8800=new_failure,
                comparison=dict(drift=str(rho),rule=rule,oldNegativeDiagonal=failure,
                                oldDiagonalNormalInterval=diagonal_check(F(2,43),old_rule,rho),
                                fullBandMissMethodPosUpperPico=naive,
                                audit=replay(*params,rho,rule,old_route,old_rule)))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--search',action='store_true')
    cli.add_argument('--same-score-search',action='store_true')
    cli.add_argument('--verify',action='store_true')
    args = cli.parse_args()
    if args.same_score_search:
        w = F(2,43)
        fam = [(w,F(t,1000),F(b,1000)) for t in range(-25,-9) for b in (31,34,37,40)]
        coarse = screen(F('.00846'),3,fam)
        fine = screen(F('.00846'),5,[v[1:4] for v in coarse[:12]])
        for _,w,t,b,k,h in fine[:3]:
            print(list(map(str,(w,t,b,k,h))),certificate(w,t,b,k,h,F('.00846'),5,segments=4))
        return
    if args.search:
        coarse = screen(F('.0085'),3,families())
        fine = screen(F('.0085'),5,[v[1:4] for v in coarse[:12]])
        for _,w,t,b,k,h in fine[:5]:
            print(list(map(str,(w,t,b,k,h))),certificate(w,t,b,k,h,F('.0085'),5),flush=True)
        return
    data = run()
    if args.verify:
        assert data==json.loads(OUT.read_text())
        print('Verified continuous threshold, counts and failure witness.')
    else:
        OUT.write_text(json.dumps(data,indent=2)+'\n')
        print(OUT.name)


if __name__=='__main__':
    main()
