"""Transport full-calibration risk certificates onto rectangles in linear field coordinates."""
import argparse
import json
from fractions import Fraction as F
from itertools import product
from math import ceil
from pathlib import Path

import numpy as np

from neighborhood_experiment import AREA, FULL, NEIGHBORHOODS, area_cover
from discrete_mixture import point_bounds
from likelihood_plane_experiment import RHO, adverse_law, nominal
from risk_neighborhood import cuts, risk_intervals
from risk_neighborhood import B, DELTA, NE, NL, UNIT, field_intervals, sqrt_interval, tiles


OUT = Path(__file__).with_name('field-transport-results.json')
GRID = OUT.with_name('field-refinement-results.json')
CHECKS = OUT.with_name('field-transport-checks.json')


def physical(a,b,rotated):
    return (a+b,a-b) if rotated else (a,b)


def source_box(original,h):
    box = field_intervals(original,h)
    # The earlier Fourier variance bounds also use marginal caps over the full grid.
    clipped = []
    for (lo,hi),(tick,col) in zip(box,((54,1),(72,0),(72,1),(72,2))):
        net,pad = tiles(DELTA,tick)
        lower = F(int(net[:,:,col].min()-pad[col]),UNIT)
        upper = F(int(net[:,:,col].max()+pad[col]),UNIT)
        clipped.append((max(lo,lower),min(hi,upper)))
    return clipped


def moment_enclosure(rect,h,rotated):
    """Tensor quadratic interpolation with an operator-norm Duhamel remainder."""
    nodes = [[a,(a+b)/2,b] for a,b in rect]
    samples = [point_bounds(physical(a,b,rotated),h) for a in nodes[0] for b in nodes[1]]
    centers = np.array([[m for m,r in row] for row in samples],object).reshape(3,3,4)
    # Lagrange nodal values to degree-two Bernstein controls (twice the matrix).
    mat = np.array([[2,0,0],[-1,4,-1],[0,0,2]],object)
    result = []
    for i,t in enumerate((F(54,32),F(72,32),F(72,32),F(72,32))):
        ctrl = (mat@centers[:,:,i]@mat.T)/F(4)
        rate = 2*t*(2 if rotated else 1)
        widths = [b-a for a,b in rect]
        # sup |z(z-1/2)(z-1)| < 1/20, and the quadratic Lebesgue constant is 5/4.
        error = rate**3*(widths[0]**3+F(5,4)*widths[1]**3)/120
        error += F(25,16)*max(row[i][1] for row in samples)
        result.append((ctrl.min()-error,ctrl.max()+error))
    test = physical(nodes[0][0]+(nodes[0][-1]-nodes[0][0])/3,
                    nodes[1][0]+(nodes[1][-1]-nodes[1][0])/3,rotated)
    check = point_bounds(test,h)
    assert all(lo<=m-r<=m+r<=hi for (lo,hi),(m,r) in zip(result,check))
    return result


def transported(src,dst,h,previous,ne=NE,nl=NL):
    (e,j,y,l),(E,J,Y,L) = src,dst
    outside = lambda a,b:max(0,a[0]-b[0],b[1]-a[1])
    dl = outside(l,L)
    de = max(0,e[0]-E[0] if h else E[1]-e[1])
    dj = max(0,(J[1]-j[1] if h else j[0]-J[0])+dl)
    assert max(abs(v) for pair in (e,E) for v in pair)+B<F('.3')
    assert sum(max(abs(v) for pair in (a,b) for v in pair)+B
               for a,b in ((j,J),(y,Y),(l,L)))+dj<F('.2')
    scores = []
    for rule,r in enumerate(previous):
        dy = outside(y,Y) if rule else max(0,Y[1]-y[1] if h else y[0]-Y[0])
        info = ne*de**2/(1-F('.3')**2)+nl*(dj**2+dy**2)/F('.8')
        upper = (sqrt_interval(F(r,UNIT))[1]+sqrt_interval(info)[1]/2)**2
        scores.append(min(UNIT,ceil(UNIT*upper)))
    return scores


def run():
    previous = json.loads(FULL.read_text())
    records = []
    for i,((original,h),base) in enumerate(zip(NEIGHBORHOODS,previous['neighborhoods'],strict=True)):
        assert base['field']==[[str(a),str(b)] for a,b in original] and base['sign']==h
        assert base['remainingPico']==[[],[]]
        src = source_box(original,h)
        if i==0:
            rectangles = [(original[0],(F(0),w)) for w in map(F,('.002','.004','.008'))]
        elif i==1:
            rectangles = [(original[0],(F(0),w)) for w in map(F,('.0005','.001','.002','.004'))]
        else:
            rectangles = [((DELTA-w,DELTA),(F(0),w)) for w in map(F,('.00001','.000012','.00002'))]
        for rect in rectangles:
            dst = moment_enclosure(rect,h,i!=0)
            sc = transported(src,dst,h,base['allCalibrationUpperPico'])
            records.append(dict(source=i,coordinates='mean_half_difference' if i else 'fields',
                                rectangle=[[str(a),str(b)] for a,b in rect],sign=h,upperPico=sc))
    return dict(rules=previous['rules'],drift=previous['drift'],cases=records)


def toy_audit():
    from risk_neighborhood import law
    def risks(m):
        early,late = law(*m)
        p = [F(0),F(0)]
        for i,a,b in product(range(2),range(4),range(4)):
            k = int(a>=2)+int(b>=2)
            j = int(a in (0,3))+int(b in (0,3))
            c = 1+i-k
            for r,cut in enumerate((c,c+2*int(k==1))):
                if j<=cut:
                    p[r] += early[i]*late[a]*late[b]
        return p
    m = (F('-.13'),F('.018'),F('.031'),F('.023'))
    box = lambda v:[(x,x) for x in v]
    ref = risks(m)
    checks = 0
    for delta in product((F('-.003'),F('.003')),repeat=4):
        nxt = tuple(x+d for x,d in zip(m,delta))
        actual = risks(nxt)
        for h in (0,1):
            before = [ceil(UNIT*(1-x if h else x)) for x in ref]
            bound = transported(box(m),box(nxt),h,before,1,2)
            assert all(UNIT*(1-x if h else x)<=v for x,v in zip(actual,bound))
            checks+=2
    return checks


def controls():
    data = json.loads(OUT.read_text())
    base = json.loads(FULL.read_text())
    rows = []
    for i,(orig,h) in enumerate(NEIGHBORHOODS):
        eligible = [r for r in data['cases'] if r['source']==i and max(r['upperPico'])<UNIT//20]
        if not eligible:
            continue
        r = eligible[-1]
        (lo,hi),(_,w) = [[F(x) for x in pair] for pair in r['rectangle']]
        a = hi if i==0 else (lo+hi)/2 if i==1 else lo
        pt = physical(a,w*F(9,10),i!=0)
        assert 0<=pt[1]<=pt[0]<=DELTA and not all(l<=x<=u for (l,u),x in zip(orig,pt))
        obs,_ = adverse_law(RHO,pt,h,B if h else -B,1)
        spec = nominal(pt,h)
        box = point_bounds(pt,h)
        assert all(abs(float(m)-v)<=1e-10 for (m,_),v in zip(box,spec))
        risk = [risk_intervals([obs],fn,32,[bool(h)])[0] for fn in cuts()]
        assert all(v[1]<=u for v,u in zip(risk,r['upperPico']))
        rows.append(dict(source=i,field=list(map(str,pt)),riskPico=risk,spectralCheckTolerance='1e-10'))
        if i==1:
            dst = moment_enclosure(((lo,hi+w),(lo-w,hi)),h,False)
            rows[-1]['axisAlignedUpperPico'] = transported(source_box(orig,h),dst,h,
                                        base['neighborhoods'][i]['allCalibrationUpperPico'])
    return dict(rules=data['rules'],physicalChecks=rows,smallExactChecks=toy_audit())


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--grid',action='store_true')
    p.add_argument('--checks',action='store_true')
    p.add_argument('--verify',action='store_true')
    args = p.parse_args()
    if args.grid:
        target,data = GRID,area_cover(4,steps=64,parent=json.loads(AREA.read_text()))
    elif args.checks:
        target,data = CHECKS,controls()
    else:
        target,data = OUT,run()
    if args.verify:
        assert data==json.loads(target.read_text())
        print('Verified',target.name)
    else:
        target.write_text(json.dumps(data,indent=2)+'\n')
        print(target.name)
