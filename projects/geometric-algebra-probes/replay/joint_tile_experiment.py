"""Rebuild the direct joint count certificate and independent discrete witness checks."""
import argparse
import json
from fractions import Fraction as F
from math import ceil, comb, floor
from pathlib import Path

import numpy as np

from joint_tile_certificate import (B, BINT, CUTOFF, DELTA, GUARD_HI, GUARD_LO, Q,
                                   JointBound, ProjectedBound, UNIT, quantile_boxes, tile_proof, tiles)
from likelihood_plane_experiment import (RHO, SHIFT, adverse_law, cutoff_function,
                                        guarded, point_bounds, released_bank, risk_intervals)


OUT = Path(__file__).with_name('joint-tile-results.json')
EDGE_OUT = OUT.with_name('joint-tile-edge.json')


def guard_audit(engine, hybrid):
    cases = []
    jumps = []
    for k in (GUARD_LO-1, GUARD_HI):
        ii = np.arange(engine.i0,engine.i0+len(engine.lookup))
        a,b = hybrid(ii,k),hybrid(ii,k+1)
        rising = np.flatnonzero(b>a)
        if len(rising):
            u = rising[len(rising)//2]
            jumps.append(list(map(int,(ii[u],k,a[u],b[u]))))
        for i in np.linspace(ii[0]+2,ii[-1]-2,7,dtype=int):
            for left,right in ((k-3,k),(k+1,k+4),(k-2,k+3),(GUARD_LO-2,GUARD_HI+2)):
                ks = np.arange(left,right+1)[None,:]
                es = np.arange(i-2,i+3)[:,None]
                actual = [fn(es,ks) for fn in (engine.old,hybrid)]
                for h in (0,1):
                    estimate = engine.extrema(i-2 if h else i+2,left,right,h)
                    expected = [int(arr.min() if h else arr.max()) for arr in actual]
                    assert list(estimate)==expected
                    cases.append(1)
    assert jumps
    return dict(rectanglesTimesSigns=sum(cases),upwardJumps=jumps)


def quantile_audit():
    checks = 0
    for n in (24,73):
        low,high,counts = quantile_boxes(n,F(1,4),16)
        edges = [F(int(a),Q) for a in np.r_[0,np.cumsum(counts)]]
        for p in map(F,('3/8','1/2','5/8')):
            cumulative = F(0)
            for k in range(n+1):
                end = cumulative+comb(n,k)*p**k*(1-p)**(n-k)
                delta = 2*(F(k,n)-p)
                if delta**2*n<=36:
                    for a,b,l,u in zip(edges,edges[1:],low,high):
                        if cumulative<b and end>a:
                            assert int(l)<=delta*UNIT<=int(u)
                            checks+=1
                cumulative = end
            assert cumulative==1
    return checks


def witnesses(engine, hybrid, projection):
    pts = [((DELTA,0),0,-B),((F('.8546'),)*2,1,B),((DELTA,DELTA),1,B)]
    result = {}
    for rho in (RHO,F('.008889')):
        prepared = [adverse_law(rho,pt,h,b,1) for pt,h,b in pts]
        laws,details = zip(*prepared)
        row = dict(models=details)
        for name,fn in [('old',engine.old),('guarded',hybrid)]:
            row[name] = risk_intervals(laws,fn,32,[bool(h) for pt,h,b in pts])
        if rho==RHO:
            direct,projected = [],[]
            for i,(pt,h,b) in enumerate(pts):
                box = point_bounds(pt,h)
                low = np.array([floor((m-r)*UNIT) for m,r in box])
                high = np.array([ceil((m+r)*UNIT) for m,r in box])
                # adverse_law moves its rational witness strictly inside both bias caps.
                center = int(b*UNIT)
                bias = max(-BINT,center-3000),min(BINT,center+3000)
                upper = engine.risk(low,high,bias,h,engine.check_caps(low,high))
                centers = np.array([round(m*UNIT) for m,r in box])
                pads = np.maximum(centers-low,high-centers)
                upper2 = projection.box(centers[:,None,None],pads,bias,h,engine.check_caps(low,high))
                assert all(row[name][i][1]<=upper[q] for q,name in enumerate(('old','guarded')))
                assert all(row[name][i][1]<=upper2[q] for q,name in enumerate(('old','guarded')))
                direct.append(upper)
                projected.append(upper2)
            row['directUpperPico'] = direct
            row['projectionUpperPico'] = projected
        else:
            assert all(row[name][0][0]>CUTOFF and max(x[0] for x in row[name][1:])>CUTOFF
                       for name in ('old','guarded'))
        result[str(rho)] = row
    return result


def refine_edge():
    early,ep = tiles(DELTA,54)
    late,lp = tiles(DELTA,72)
    t,h = 22,0
    net = np.concatenate((early[t,h,1:2],late[t,h]))
    rows = []
    for steps,budget in ((64,255),(128,511)):
        engine = ProjectedBound(steps,early_bins=True)
        result = tile_proof(engine,net,np.r_[ep[1],lp],h,budget)
        rows.append(dict(steps=steps,budget=budget,**result))
        if max(result['upperPico'])<CUTOFF:
            break
    return dict(tile=t,sign=h,drift=str(RHO),rules=['old','guarded'],refinements=rows)


def coverage_summary():
    main,edge = [json.loads(p.read_text()) for p in (OUT,EDGE_OUT)]
    assert main['drift']==edge['drift']==str(RHO) and main['rules']==edge['rules']
    rows = main['tiles']+main['projected']+main['chords']
    rows += [dict(x,tile=edge['tile'],sign=edge['sign']) for x in edge['refinements']]
    summary = {}
    for rule,name in enumerate(main['rules']):
        upper = {(t,h):min(r['upperPico'][rule] for r in rows if (r['tile'],r['sign'])==(t,h))
                 for t in range(28) for h in (0,1)}
        pending = [t for t in range(28) if max(upper[t,0],upper[t,1])>=CUTOFF]
        area = F(0)
        for i in range(7):
            dx = min(F(i+1,8),DELTA)-F(i,8)
            for j in range(i+1):
                if i*(i+1)//2+j not in pending:
                    dy = min(F(j+1,8),DELTA)-F(j,8)
                    area += dx*dy/(2 if i==j else 1)
        summary[name] = dict(passed=28-len(pending),pending=pending,
                             coveredAreaFraction=str(2*area/DELTA**2),
                             pendingUpperPico=[[upper[t,0],upper[t,1]] for t in pending])
    return summary


def run():
    engine = JointBound(4)
    hybrid = guarded(cutoff_function(released_bank(),SHIFT),engine.old)
    bank = released_bank()
    assert all(ci>0 and ck<0 and cj<0 for (_,ci,_,ck,cj),_ in bank)
    early,ep = tiles(DELTA,54)
    late,lp = tiles(DELTA,72)
    pad = np.r_[ep[1],lp]
    rows = []
    for t in range(28):
        for h in (0,1):
            net = np.concatenate((early[t,h,1:2],late[t,h]))
            rows.append(dict(tile=t,sign=h,**tile_proof(engine,net,pad,h,511)))
    passes = [[t for t in range(28) if max(rows[2*t+h]['upperPico'][rule] for h in (0,1))<CUTOFF]
              for rule in (0,1)]
    projection = ProjectedBound(32)
    refined = []
    for t,h in ((21,0),(22,0),(26,1),(27,1)):
        net = np.concatenate((early[t,h,1:2],late[t,h]))
        refined.append(dict(tile=t,sign=h,**tile_proof(projection,net,pad,h,1023)))
    early_bins = ProjectedBound(32,early_bins=True)
    chords = []
    for t in (21,22):
        net = np.concatenate((early[t,0,1:2],late[t,0]))
        chords.append(dict(tile=t,sign=0,**tile_proof(early_bins,net,pad,0,255)))
    best = {(r['tile'],r['sign']):r['upperPico'] for r in rows}
    for r in refined+chords:
        key = (r['tile'],r['sign'])
        best[key] = list(map(min,best[key],r['upperPico']))
    combined = [[t for t in range(28) if max(best[t,h][rule] for h in (0,1))<CUTOFF]
                for rule in (0,1)]
    return dict(drift=str(RHO),budget=511,steps=4,rules=['old','guarded'],tiles=rows,passes=passes,
                projectionBudget=1023,projectionSteps=32,projected=refined,
                chordBudget=255,chords=chords,combinedPasses=combined,
                quantileAtomChecks=quantile_audit(),guardAudit=guard_audit(engine,hybrid),
                discrete=witnesses(engine,hybrid,early_bins))


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--verify',action='store_true')
    cli.add_argument('--edge',action='store_true',help='refine the positive-sign boundary on tile 22')
    cli.add_argument('--summary',action='store_true',help='combine the two saved field certificates')
    args = cli.parse_args()
    if args.summary:
        print(json.dumps(coverage_summary(),indent=2))
        raise SystemExit(0)
    output = EDGE_OUT if args.edge else OUT
    data = json.loads(json.dumps(refine_edge() if args.edge else run()))
    if args.verify:
        assert data==json.loads(output.read_text())
        print('Verified',output.name)
    else:
        output.write_text(json.dumps(data,indent=2)+'\n')
        print(output.name,data.get('combinedPasses',data.get('refinements')))
