"""Reproduce point-neighborhood bounds and count fully calibrated dyadic field cells."""
import argparse
import json
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path

import numpy as np

from joint_tile_certificate import BINT, CUTOFF, ProjectedBound, bounds, split_field
from likelihood_plane_experiment import adverse_law, point_bounds
from risk_neighborhood import (B, DELTA, RHO, UNIT, bias_band, bound_box, cubic_weights, cuts,
                               extreme, field_intervals, law, risk_intervals, tiles)


OUT = Path(__file__).with_name('neighborhood-results.json')
AREA = OUT.with_name('neighborhood-area.json')
BIAS = OUT.with_name('neighborhood-bias.json')
CONTROL = OUT.with_name('neighborhood-control.json')
PROFILE = OUT.with_name('neighborhood-calibration.json')
FULL = OUT.with_name('neighborhood-full.json')
WIDE = F('.00015')
D = DELTA
NEIGHBORHOODS = [
    (((D-F('.00001'),D),(0,F('.001'))),0),
    (((F('.854596'),F('.854604')),)*2,1),
    (((D-F('.00001'),D),)*2,1),
]


def finite_audit():
    """Enumerate all six late draws' counts using exact binomial probabilities."""
    ne,n = 3,6
    def pmf(m,k,p):
        return comb(m,k)*p**k*(1-p)**(m-k)
    def distribution(e,j,y,l):
        py = (1+y)/2
        u,v = ((1+(j+l)/(1+y))/2,(1+(j-l)/(1-y))/2)
        for k in range(n+1):
            weights = [F(0)]*(n+1)
            for a in range(k+1):
                for b in range(n-k+1):
                    weights[a+b] += pmf(k,a,u)*pmf(n-k,b,v)
            for i in range(ne+1):
                w = pmf(n,k,py)*pmf(ne,i,(1+e)/2)
                for joint,p in enumerate(weights):
                    yield i,k,joint,w*p
    def probabilities(e,j,y,l):
        out = [F(0),F(0)]
        for i,k,b,p in distribution(e,j,y,l):
            old = i-k+2
            for a,cut in enumerate((old,old+4*int(2<=k<=4))):
                out[a] += p*int(b<=cut)
        return out
    grid = (-F(1,4),F(0),F(1,4))
    def lower_tail(k,y):
        return sum(pmf(n,b,(1+y)/2) for b in range(k))
    pad = sum(lower_tail(k,grid[0])-lower_tail(k,grid[-1]) for k in (2,5))
    checks = 0
    for l in grid:
        positive = probabilities(grid[-1],grid[0],grid[0],l)
        negative = probabilities(grid[0],grid[-1],grid[-1],l)
        for e in grid:
            for j in grid:
                for y in grid:
                    for a,p in enumerate(probabilities(e,j,y,l)):
                        assert p<=positive[a]+a*pad and 1-p<=1-negative[a]+a*pad
                        checks+=2
    # A rule with one upward switch realizes the full crossing charge, even with fixed J mean.
    edge = 3
    jump = lower_tail(edge,grid[0])-lower_tail(edge,grid[-1])
    assert jump>0
    return dict(exactInequalities=checks,singleGuardExactIncrease=str(jump),draws=[ne,n])


def audit_interpolation():
    # Two early and three late independent draws with affine category probabilities.
    # Enumerate their entire record space and build the exact event polynomial.
    from math import prod
    from risk_neighborhood import law, sqrt_interval
    (p,q) = law(F(-1,5),F(1,20),F(1,10),F(1,50))
    (dp,dq) = law(F(-1,5)+F(1,100),F(1,20),F(1,10)+F(1,100),F(1,50))
    deltas = [[100*(y-x) for x,y in zip(a,b)] for a,b in ((p,dp),(q,dq))]
    base = [p,p,q,q,q]
    slopes = [deltas[0]]*2+[deltas[1]]*3
    coeff = [F(0)]*6
    fourth = F(0)
    variance = F(0)
    for record in product(*(range(len(x)) for x in base)):
        prob = prod(row[i] for row,i in zip(base,record))
        scores = [der[i]/row[i] for row,der,i in zip(base,slopes,record)]
        fourth_score = sum(prod(v) for v in combinations(scores,4))
        variance += prob*fourth_score**2
        joint = sum(i in (0,3) for i in record[2:])
        k = sum(i>=2 for i in record[2:])
        if joint<=sum(record[:2])-k+2*int(k==1):
            poly = [F(1)]
            for family,der,index in zip(base,slopes,record):
                poly = [family[index]*a+der[index]*b for a,b in zip(poly+[0],[0]+poly)]
            coeff = [a+b for a,b in zip(coeff,poly)]
            fourth += prob*fourth_score
    infos = [sum(d*d/q for d,q in zip(der,row)) for der,row in zip(slopes,base)]
    assert coeff[4]==fourth and variance==sum(prod(v) for v in combinations(infos,4))
    width = F(1,10)
    def risk(x):
        return sum(v*x**i for i,v in enumerate(coeff))
    nodes = [risk(width*F(i,3)) for i in range(4)]
    controls = cubic_weights(16)
    pairs = [[a,a+width*d] for row,der in zip(base,slopes) for a,d in zip(row,der)]
    info = sum(d*d/min(pair) for d,pair in zip((d for der in slopes for d in der),pairs))
    err = sqrt_interval(info**4/24)[1]*width**4/162
    for i in range(65):
        x = F(i,64)
        v = sum(nodes[j]*prod((3*x-k)/(j-k) for k in range(4) if j!=k) for j in range(4))
        m = 4*min(15,i//4)
        hull = [sum(a*b for a,b in zip(row,nodes)) for row in controls[m:m+4]]
        assert min(hull)<=v<=max(hull) and abs(risk(width*x)-v)<=err
    return dict(records=2**2*4**3,offNodeAndEndpointChecks=65,
                fourthCoefficient=str(fourth),fourthScoreVariance=str(variance))


def local_checks():
    result = []
    for rect,h in NEIGHBORHOODS:
        short = (B-F('.000001'),B) if h else (-B,-B+F('.000001'))
        box = field_intervals(rect,h)
        certificate = bound_box(box,short,h)
        # An untrained interior point with calibrated offsets near the adverse side.
        pt = tuple((lo+hi)/2 for lo,hi in rect)
        m = point_bounds(pt,h)
        assert all(lo<=v-r<=v+r<=hi for (lo,hi),(v,r) in zip(box,m))
        obs,_ = adverse_law(RHO,pt,h,sum(short)/2,-1)
        discrete = [risk_intervals([obs],fn,32,[bool(h)])[0] for fn in cuts()]
        assert all(r[1]<=upper for r,upper in zip(discrete,certificate['upperPico']))
        result.append(dict(field=[[str(a),str(b)] for a,b in rect],sign=h,
                           shortBias=list(map(str,short)),midpointDiscretePico=discrete,**certificate))
    return result


def bias_checks():
    from concurrent.futures import ProcessPoolExecutor
    # A physical control net is prepared once, before dispatching the three independent boxes.
    tasks = [(field_intervals(rect,h),(B-WIDE,B) if h else (-B,-B+WIDE),h)
             for rect,h in NEIGHBORHOODS]
    with ProcessPoolExecutor(max_workers=3) as pool:
        futures = [pool.submit(bias_band,*task) for task in tasks]
        rows = [f.result() for f in futures]
    return dict(rules=['old','guarded'],drift=str(RHO),neighborhoods=[
        dict(field=[[str(a),str(b)] for a,b in rect],sign=h,**r)
        for (rect,h),r in zip(NEIGHBORHOODS,rows)])


def control_checks():
    rows = []
    for rect,h in NEIGHBORHOODS:
        band = (B-WIDE,B) if h else (-B,-B+WIDE)
        e,j,ylo,yhi,_,lhi = extreme(field_intervals(rect,h),band,h)
        artificial = law(e,j,yhi if h else ylo,lhi)
        pt = tuple((lo+hi)/2 for lo,hi in rect)
        obs,details = adverse_law(RHO,pt,h,sum(band)/2,1)
        intervals = [risk_intervals([artificial,obs],fn,32,[bool(h)]*2) for fn in cuts()]
        rows.append(dict(physicalWitness=details,independentCornerPico=[r[0] for r in intervals],
                         physicalMidpointPico=[r[1] for r in intervals]))
    return dict(rules=['old','guarded'],drift=str(RHO),rows=rows)


def calibration_cover():
    exact = json.loads(BIAS.read_text())
    assert exact['drift']==str(RHO)
    engine = ProjectedBound(64,early_bins=True)
    profiles = []
    for (rect,h),cert in zip(NEIGHBORHOODS,exact['neighborhoods'],strict=True):
        assert cert['field']==[[str(a),str(b)] for a,b in rect] and cert['sign']==h
        raw = field_intervals(rect,h)
        centers = np.array([round((a+b)*UNIT/2) for a,b in raw])
        pads = np.array([max(c-int(a*UNIT),int(b*UNIT)-c) for c,(a,b) in zip(centers,raw)])
        net = centers[:,None,None]
        slope = engine.check_caps(*bounds(net,pads))
        lo,hi = [int(F(v)*UNIT) for v in cert['shortBias']]
        knot = int((RHO-B if h else B-RHO)*UNIT)
        edges = sorted({-BINT+i*2*BINT//100 for i in range(101)}|{lo,hi,knot})
        rows = []
        for a,b in zip(edges,edges[1:]):
            values = list(engine.box(net,pads,(a,b),h,slope))
            if lo<=a and b<=hi:
                values = list(map(min,values,cert['upperPico']))
            rows.append(dict(biasPico=[a,b],upperPico=values))
        pending = []
        for r in (0,1):
            runs = []
            for row in rows:
                a,b = row['biasPico']
                if row['upperPico'][r]>=CUTOFF:
                    if runs and runs[-1][1]==a:
                        runs[-1][1] = b
                    else:
                        runs.append([a,b])
            pending.append(runs)
        profiles.append(dict(field=cert['field'],sign=h,bins=rows,pendingPico=pending,
                             coveredFraction=[str(1-F(sum(b-a for a,b in xs),2*BINT)) for xs in pending]))
    return dict(drift=str(RHO),rules=['old','guarded'],profiles=profiles)


def finish_calibrations():
    from concurrent.futures import ProcessPoolExecutor
    profile = json.loads(PROFILE.read_text())
    assert profile['drift']==str(RHO)
    # Split at the physical clamp and keep the fourth-order pad small near the threshold.
    edges = [list(map(F,x.split())) for x in (
        '-.00485 -.00445 -.00405 -.00388 -.0036','.0044 .00485','.0046 .00485')]
    with ProcessPoolExecutor(max_workers=3) as pool:
        tasks = []
        for (rect,h),xs in zip(NEIGHBORHOODS,edges,strict=True):
            field = field_intervals(rect,h)
            tasks.append([pool.submit(bias_band,field,(a,b),h) for a,b in zip(xs,xs[1:])])
        parts = [[job.result() for job in batch] for batch in tasks]
    result = []
    for ((rect,h),p,added) in zip(NEIGHBORHOODS,profile['profiles'],parts,strict=True):
        assert p['field']==[[str(a),str(b)] for a,b in rect] and h==p['sign']
        upper = [0,0]
        gaps = [[],[]]
        expected = -BINT
        for row in p['bins']:
            l,r = row['biasPico']
            assert expected==l<r
            expected = r
            ranges = [(int(F(a['shortBias'][0])*UNIT),int(F(a['shortBias'][1])*UNIT),a['upperPico'])
                      for a in added]
            knots = sorted({l,r}|{v for a,b,s in ranges for v in (a,b) if l<v<r})
            for u,v in zip(knots,knots[1:]):
                candidates = [row['upperPico']]+[s for a,b,s in ranges if a<=u<v<=b]
                for rule in (0,1):
                    best = min(s[rule] for s in candidates)
                    upper[rule] = max(upper[rule],best)
                    if best>=CUTOFF:
                        gaps[rule].append([u,v])
        assert expected==BINT
        result.append(dict(field=p['field'],sign=h,remainingPico=gaps,
                           allCalibrationUpperPico=upper,additionalBands=added))
    return dict(drift=str(RHO),rules=profile['rules'],neighborhoods=result)


def summarize():
    area,local,bands,control,full = [json.loads(p.read_text()) for p in (AREA,OUT,BIAS,CONTROL,FULL)]
    assert all(r['drift']==str(RHO) and r['rules']==['old','guarded']
               for r in (area,local,bands,control,full))
    points = []
    for a,b,c,d in zip(local['neighborhoods'],bands['neighborhoods'],control['rows'],
                       full['neighborhoods'],strict=True):
        assert a['field']==b['field']==d['field']
        assert a['sign']==b['sign']==d['sign']==c['physicalWitness']['sign']
        pt = [F(v) for v in c['physicalWitness']['field']]
        assert all(F(l)<=x<=F(r) for x,(l,r) in zip(pt,a['field'],strict=True))
        for i in range(2):
            assert c['independentCornerPico'][i][0]>CUTOFF
            assert c['physicalMidpointPico'][i][1]<=b['upperPico'][i]
            assert max(a['midpointDiscretePico'][i][1],c['physicalMidpointPico'][i][1])<=d['allCalibrationUpperPico'][i]
        points.append(dict(field=d['field'],sign=d['sign'],upperPico=d['allCalibrationUpperPico'],
                           certified=[not gaps for gaps in d['remainingPico']]))
    return dict(rules=full['rules'],drift=full['drift'],area=area['summary'],neighborhoods=points)


def partition(net,depth):
    blocks = [(0,0,net)]
    for _ in range(depth):
        blocks = [(2*x+a,2*y+b,n2) for x,y,n in blocks
                  for a,n1 in enumerate(split_field(n,0)) for b,n2 in enumerate(split_field(n1,1))]
    return blocks


def area_cover(depth=3,*,steps=32,parent=None):
    side = 2**depth
    engine = ProjectedBound(steps,early_bins=True)
    inherited = {}
    if parent is not None:
        assert parent['drift']==str(RHO) and 0<=parent['depth']<depth and parent['rules']==['old','guarded']
        inherited = {(r['tile'],*r['cell']):r['upperPico'] for r in parent['cells']}
    early,ep = tiles(D,54)
    late,lp = tiles(D,72)
    pad = np.r_[ep[1],lp]+2*depth
    rows = []
    for tile,h in ((21,0),(27,1)):
        net = np.concatenate((early[tile,h,1:2],late[tile,h]))
        knot = int((RHO-B if h else B-RHO)*UNIT)
        edges = sorted({-BINT+2*BINT*i//16 for i in range(17)}|{knot})
        # An unresolved early-exit cell receives the trivial bound for any unchecked bias.
        order = list(zip(edges,edges[1:]))
        if h:
            order.reverse()
        for x,y,child in partition(net,depth):
            if tile==27 and y>x:
                continue
            shift = depth-parent['depth'] if inherited else 0
            cap = inherited[tile,x>>shift,y>>shift] if inherited else [UNIT,UNIT]
            slope = engine.check_caps(*bounds(child,pad))
            upper = [0,0]
            def visit(lo,hi,level,cap):
                sc = tuple(map(min,engine.box(child,pad,(lo,hi),h,slope),cap))
                if max(sc)<CUTOFF or level==0:
                    return sc
                middle = (lo+hi)//2
                return tuple(map(max,visit(lo,middle,level-1,sc),visit(middle,hi,level-1,sc)))
            for a,b in order if max(cap)>=CUTOFF else []:
                upper = list(map(max,upper,visit(a,b,2,(UNIT,UNIT))))
                if min(upper)>=CUTOFF:
                    upper = [UNIT,UNIT]
                    break
            upper = list(map(min,upper,cap)) if max(cap)>=CUTOFF else list(cap)
            width = (D-F(3,4))/side
            area = (width*F(1,8)/side if tile==21 else width**2/(2 if x==y else 1))
            rows.append(dict(tile=tile,sign=h,cell=[x,y],area=str(area),upperPico=upper))
    # Round 32 established both signs outside these tiles, and the opposite sign within each.
    prev = json.loads(OUT.with_name('joint-tile-results.json').read_text())
    edge = json.loads(OUT.with_name('joint-tile-edge.json').read_text())
    prior = prev['tiles']+prev['projected']+prev['chords']
    prior += [dict(r,tile=edge['tile'],sign=edge['sign']) for r in edge['refinements']]
    assert edge['drift']==prev['drift']==str(RHO)
    denom = D**2/2
    pending = sum(F(r['area']) for r in rows)
    assert pending==(D-F(3,4))/8+(D-F(3,4))**2/2
    stats = []
    for rule in range(2):
        unproved = {(t,h) for t in range(28) for h in range(2) if min(
            r['upperPico'][rule] for r in prior if (r['tile'],r['sign'])==(t,h))>=CUTOFF}
        assert unproved=={(21,0),(27,1)}
        gained = sum(F(r['area']) for r in rows if r['upperPico'][rule]<CUTOFF)
        stats.append(dict(newFraction=str(gained/denom),totalFraction=str(1-(pending-gained)/denom),
                          certifiedCells=[sum(r['tile']==t and r['upperPico'][rule]<CUTOFF
                                              for r in rows) for t in (21,27)]))
    return dict(depth=depth,drift=str(RHO),rules=['old','guarded'],cells=rows,summary=stats)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--area',action='store_true')
    cli.add_argument('--bias',action='store_true')
    cli.add_argument('--control',action='store_true')
    cli.add_argument('--profile',action='store_true')
    cli.add_argument('--full',action='store_true')
    cli.add_argument('--verify',action='store_true')
    cli.add_argument('--audit',action='store_true')
    cli.add_argument('--summary',action='store_true')
    args = cli.parse_args()
    if args.audit:
        print(json.dumps(dict(coupling=finite_audit(),interpolation=audit_interpolation()),indent=2))
        raise SystemExit(0)
    if args.summary:
        print(json.dumps(summarize(),indent=2))
        raise SystemExit(0)
    if sum((args.area,args.bias,args.control,args.profile,args.full))>1:
        cli.error('choose one experiment per run')
    if args.area:
        data,target = area_cover(),AREA
    elif args.bias:
        data,target = bias_checks(),BIAS
    elif args.control:
        data,target = control_checks(),CONTROL
    elif args.profile:
        data,target = calibration_cover(),PROFILE
    elif args.full:
        data,target = finish_calibrations(),FULL
    else:
        data = dict(rules=['old','guarded'],drift=str(RHO),neighborhoods=local_checks(),audit=finite_audit())
        target = OUT
    if args.verify:
        assert data==json.loads(target.read_text())
        print('Verified',target.name)
    else:
        target.write_text(json.dumps(data,indent=2)+'\n')
        print(target.name)
