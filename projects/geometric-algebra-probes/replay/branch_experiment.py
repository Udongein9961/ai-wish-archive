"""Audit leakage of the ring flux signal under a single tunable Ising bond."""
import argparse
import json
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import ceil, factorial, floor
from pathlib import Path
from random import Random

from local_field_experiment import full_integer, screen
from local_field_certificate import UNITS, conditional_gap, envelope, moments24
from ring_experiment import spin_moments
import numpy as np


DATA = Path(__file__).with_name('branch-results.json')
RING = [(0,1,1),(0,2,1),(1,3,1),(2,4,1),(3,5,1),(4,5,1)]
FIELDS = (0,0,0,1,-1,1,2)
MASKS = [p for p in range(1,128) if p.bit_count() <= 2]
T = F(9,4)
THRESHOLD = UNITS // 100
ALPHA = F(24,25)**2  # largest attenuation among the admissible probes


def graph(root, bond):
    return RING + [(root,6,bond)]


def fields_at(root, root_field=None, leaf_field=2):
    fields = list(FIELDS)
    fields[6] = leaf_field
    if root_field is not None:
        fields[root] = root_field
    return fields


@lru_cache(None)
def node(root, bond, count=128, horizon=T, root_field=None, leaf_field=2):
    edges = graph(root,bond)
    fields = fields_at(root,root_field,leaf_field)
    active = [i for i,g in enumerate(fields) if g]
    centers, error, _ = conditional_gap(7,edges,fields,active,horizon,count,MASKS)
    deriv = [moments24(edges,fields,p) for p in MASKS]
    cert = envelope(centers,error,1,0,0,horizon,MASKS,deriv,count)
    return centers,error,cert


def pack_node(root,bond,count=128,horizon=T,root_field=None,leaf_field=2):
    _,error,cert = node(root,bond,count,horizon,root_field,leaf_field)
    winner,tick = cert['witness']
    competitor = max(hi for p,_,hi in cert['bounds'] if p != winner)
    margin = F(cert['lower']-THRESHOLD,UNITS)
    # exp(3)>20; Hoeffding for +/-1 midpoint tests with mean drifts of +/-0.005.
    shots = ceil(24/margin**2) if margin > 0 else None
    return dict(root=root,bond=str(bond),ticks=count,T=str(horizon),
                rootField=str(fields_at(root,root_field,leaf_field)[root]),leafField=str(leaf_field),
                lower=cert['lower'],upper=cert['upper'],witnessMask=winner,witnessTick=tick,
                competitorUpper=competitor,sampleErrorPico=ceil(UNITS*error),
                sufficientShots5pct=shots,
                randomProbeMeanPeak=[sum(lo for _,lo,_ in cert['bounds'])//len(MASKS),
                                     ceil(F(sum(hi for _,_,hi in cert['bounds']),len(MASKS)))],
                countAboveThreshold=[sum(lo>THRESHOLD for _,lo,_ in cert['bounds']),
                                     sum(hi>THRESHOLD for _,_,hi in cert['bounds'])])


def signed_moment_polynomials(root,fields,sign,depth):
    """Coefficients of ||ad_H^j(X_p)||^2 in the leaf bond; exact Python integers."""
    # Label is z*128+x for the orthonormal operator X^x Z^z.
    terms = [((1<<a)|(1<<b),0,w*(sign if i==0 else 1),0)
             for i,(a,b,w) in enumerate(RING)]
    terms += [(0,1<<i,g,0) for i,g in enumerate(fields) if g]
    terms += [((1<<root)|(1<<6),0,1,1)]

    @lru_cache(None)
    def outgoing(label):
        z,x = divmod(label,128)
        result = []
        for a,b,weight,degree in terms:
            left = (a&x).bit_count()%2
            right = (b&z).bit_count()%2
            if left != right:
                result.append((((z^a)<<7)|(x^b),2*(right-left)*weight,degree))
        return result

    result = {}
    for p in MASKS:
        state = {p:{0:1}}
        norms = []
        for j in range(1,depth+1):
            nxt = defaultdict(lambda:defaultdict(int))
            for label,poly in state.items():
                for target,weight,shift in outgoing(label):
                    row = nxt[target]
                    for k,v in poly.items():
                        row[k+shift] += weight*v
            state = {label:{k:v for k,v in row.items() if v} for label,row in nxt.items()}
            coeff = [0]*(2*j+1)
            for row in state.values():
                for k,v in row.items():
                    coeff[2*k] += v*v
                for (k,v),(l,w) in combinations(row.items(),2):
                    coeff[k+l] += 2*v*w
            assert not any(coeff[1::2])
            norms.append(coeff)
        result[p] = norms
    return result


def first_response(root,leaf_field=2,depth=10):
    fields = fields_at(root,leaf_field=leaf_field)
    plus = signed_moment_polynomials(root,fields,1,depth)
    minus = signed_moment_polynomials(root,fields,-1,depth)
    earliest = {}
    for p in MASKS:
        for j,(a,b) in enumerate(zip(plus[p],minus[p]),1):
            coeff = {str(k):str(F((-1)**j*(v-w),factorial(2*j)))
                     for k,(v,w) in enumerate(zip(a,b)) if v != w}
            if coeff:
                earliest[str(p)] = dict(timeDegree=2*j,coeffByBondPower=coeff)
                break
    # Independent scalar spin recurrence on both flux sectors at two signed bonds.
    for sign,table in [(1,plus),(-1,minus)]:
        for w in (-2,1):
            edges = graph(root,w)
            a,b,v = edges[0]
            edges[0] = (a,b,sign*v)
            for p in MASKS:
                evaluated = [sum(c*w**k for k,c in enumerate(co)) for co in table[p]]
                assert evaluated == spin_moments(edges,fields,p,depth)
    return dict(root=root,leafField=leaf_field,testedTimeDegree=2*depth,
                leading=earliest,zeroThroughTest=[p for p in MASKS if str(p) not in earliest])


def coefficient_test(root,mask,power):
    """Test whether [bond^power] F(mask,t) is identically zero by Cayley-Hamilton."""
    terms = [((1<<a)|(1<<b),0,w,0,i==0) for i,(a,b,w) in enumerate(RING)]
    terms += [(0,1<<i,g,0,False) for i,g in enumerate(FIELDS) if g]
    terms += [((1<<root)|(1<<6),0,1,1,False)]

    def neighbors(vertex,reverse):
        label,degree = vertex
        z,x = divmod(label,128)
        for a,b,w,shift,target in terms:
            new_degree = degree-shift if reverse else degree+shift
            left,right = (a&x).bit_count()%2,(b&z).bit_count()%2
            if left != right and 0 <= new_degree <= power:
                yield ((((z^a)<<7)|(x^b),new_degree),2*(right-left)*w,target)

    def reachable(start,reverse):
        seen = {start}
        work = [start]
        while work:
            for neighbor,_,_ in neighbors(work.pop(),reverse):
                if neighbor not in seen:
                    seen.add(neighbor)
                    work.append(neighbor)
        return seen

    start,end = (mask,0),(mask,power)
    vertices = sorted(reachable(start,False) & reachable(end,True))
    index = {v:i for i,v in enumerate(vertices)}
    d = len(vertices)
    row = dict(root=root,mask=mask,bondPower=power,dimensionPerSign=d)
    if not d:
        return dict(row,identicallyZero=True,checkedTimeCoefficients=0)
    # Restriction preserves every walk from input to output. Pair both model signs.
    # Store incoming edges to make each integer coordinate a short dot product.
    lanes = [[] for _ in vertices]
    for j,v in enumerate(vertices):
        for neighbor,w,target in neighbors(v,False):
            if neighbor in index:
                lanes[index[neighbor]].append((j,w,-w if target else w))
    a = [0]*d
    a[index[start]] = 1
    b = a.copy()
    for m in range(2*d):
        diff = a[index[end]]-b[index[end]]
        if diff:
            assert m%2==0
            return dict(row,identicallyZero=False,firstTimeDegree=m,
                        coefficient=str(F((-1)**(m//2)*diff,factorial(m))))
        a = [sum(a[j]*w for j,w,_ in lane) for lane in lanes]
        b = [sum(b[j]*w for j,_,w in lane) for lane in lanes]
    return dict(row,identicallyZero=True,checkedTimeCoefficients=2*d)


def first_crossing():
    # Cover the entire prefix, using curvature of each individual signed curve in the bond.
    low,high = F(2168,16384),F(2169,16384)
    def endpoint(x):
        if x == 0:
            return 0
        return node(5,x,256)[2]['upper']
    slabs = []
    def cover(a,b,ua,ub,depth=0):
        cap = max(ua,ub) + ceil(UNITS*ALPHA*T*T*(b-a)**2)
        if cap < THRESHOLD:
            slabs.append(dict(a=str(a),b=str(b),Ua=ua,Ub=ub,upper=cap))
            return
        if depth >= 20 or max(ua,ub) >= THRESHOLD:
            raise ValueError(f'unresolved slab {a} to {b}; endpoint bounds {ua}, {ub}')
        # Bisect on a modest-denominator dyadic grid, including near the prescribed endpoint.
        base = 1
        while F(floor(a*base)+1,base) >= b:
            base *= 2
        mid = F(floor(a*base)+1,base)
        um = endpoint(mid)
        cover(a,mid,ua,um,depth+1)
        cover(mid,b,um,ub,depth+1)
    cover(F(0),low,0,endpoint(low))
    witness = pack_node(5,high,256)
    assert witness['lower'] > THRESHOLD and witness['competitorUpper'] < THRESHOLD
    return dict(low=str(low),high=str(high),witness=witness,subthresholdSlabs=slabs)


def side_cover():
    # Cubic interpolation on (-1,0,1,2)*h about each left endpoint.
    # The signed curve at -h equals that at h. At the top one extra node is needed.
    h = F(1,8)
    values = [0]+[node(3,j*h,96)[2]['upper'] for j in range(1,34)]
    remainder = ALPHA*2*(2*T)**4*h**4*F(9,16)/factorial(4)
    caps = []
    for i in range(32):
        peak = max(values[abs(i+d)] for d in (-1,0,1,2))
        caps.append(ceil(F(5,4)*peak + UNITS*remainder))
    assert max(caps) < THRESHOLD
    return dict(root=3,spacing=str(h),ticks=96,nodeUpper=values,slabUpper=caps)


def susceptibility(root,mask,tick):
    h = F(1,32)
    count = 128
    t = T*tick/count
    alpha = ALPHA**mask.bit_count()
    j = MASKS.index(mask)
    v,e,_ = node(root,h,count)
    w,f,_ = node(root,2*h,count)
    center = alpha*F(int(16*v[tick,j]-w[tick,j]),UNITS)/(12*h*h)
    error = alpha*((16*e+f)/(12*h*h) + F(20,3)*2*(2*t)**6*h**4/factorial(6))
    return dict(root=root,mask=mask,time=str(t),h=str(h),lower=floor(UNITS*(center-error)),
                upper=ceil(UNITS*(center+error)))


def strong_numerator(edges,fields,root,tip,t):
    """A local upper bound on |bond| times the unattenuated ring flux gap."""
    v = abs(fields[root])+abs(fields[tip])
    c = 0
    for a,b,w in edges:
        if {a,b} == {root,tip}:
            continue
        for endpoint in (root,tip):
            if endpoint in (a,b):
                c += 2*abs(w*fields[endpoint])
    return 4*v + 2*t*(c+v*v)


def bridge_audit():
    # Different signed rings and two-site exteriors. Test both weak-variable symmetries,
    # the two-axis bound and large detuning with full-system spectral traces.
    rows = []
    times = np.array([0.,0.125,0.5,1.,1.5])
    for seed in range(7100,7104):
        rng = Random(seed)
        n = 4 if seed%2==0 else 6
        root,tip = rng.randrange(n),n
        weight = lambda: rng.choice([-2,-1,1,2])
        edges = [(j,(j+1)%n,weight()) for j in range(n)] + [(tip,tip+1,weight())]
        g = [F(weight(),2) for _ in range(n+2)]
        masks = [p for p in range(1,1<<(n+2)) if p.bit_count()<n//2]
        def scores(w,root_sign=1):
            fields = [float(a) for a in g]
            fields[root] *= root_sign
            h = screen.FullSpectrum(n+2,edges+[(root,tip,float(w))],fields,times)
            return h.scores(masks,np.arange(len(times)))
        diffs = []
        for w in (F(1,8),F(2),F(8192)):
            observed = scores(w)
            parity_error = max(float(np.max(abs(observed-scores(-w)))),
                               float(np.max(abs(observed-scores(w,-1)))))
            # At the largest w the eigensolver resolves phases of order 10^4.
            assert parity_error < 1e-10
            bounds = [min(F(2),4*t*t*w*w,8*t**4*w*w*g[root]**2,
                          strong_numerator(edges,g,root,tip,t)/abs(w))
                      for t in map(F,times)]
            assert np.all(abs(observed) <= np.array(bounds,dtype=float)[:,None]+1e-10)
            diffs.append(dict(bond=str(w),parityMaxDifference=parity_error,
                              sampledMaxAbsGap=float(np.max(abs(observed))),
                              terminalUnattenuatedBound=str(bounds[-1])))
        rows.append(dict(seed=seed,ringSize=n,edges=edges,root=root,fields=list(map(str,g)),
                         probeCount=len(masks),times=list(times),checks=diffs))
    return rows


def audit():
    cases = [(5,F(1,8),2),(5,F(2169,16384),2),(5,F(-2),2),(5,F(32),2),
             (5,F(1),0),(3,F(3,2),2),(4,F(3,2),2),(0,F(2),2),(1,F(2),2),(2,F(2),2)]
    largest = 0.
    rows = []
    for root,w,leaf_field in cases:
        count = 64 if abs(w)<8 else 128
        centers,error,_ = node(root,w,count,leaf_field=leaf_field)
        ticks = np.arange(0,count+1,4)
        times = ticks*float(T)/count
        g = fields_at(root,leaf_field=leaf_field)
        spec = screen.FullSpectrum(7,graph(root,float(w)),g,times)
        observed = spec.scores(MASKS,np.arange(len(times)))
        diff = float(np.max(abs(observed-centers[ticks]/UNITS)))
        assert diff < float(error)+1e-13
        largest = max(largest,diff)
        row = dict(root=root,bond=str(w),leafField=leaf_field,comparisons=len(ticks)*len(MASKS),
                   points=list(map(int,ticks)),totalTicks=count,maxSpectralDifference=diff)
        if (root,w,leaf_field) in [(5,F(1,8),2),(3,F(3,2),2),(5,F(1),0),(5,F(-2),2)]:
            nums,den,err,_ = full_integer(7,graph(root,w),g,T,2,count)
            # Compare rational intervals with arbitrary-precision cross multiplication.
            residual = max(abs(nums*UNITS-centers.astype(object)*den).flat)
            assert F(int(residual),den*UNITS) <= err+error
            row['independentIntegerNodes'] = (count+1)*len(MASKS)
            row['integerMaxDifferencePico'] = ceil(F(int(residual),den))
        rows.append(row)
    return dict(cases=rows,maxSpectralDifference=largest)


def run():
    moments = [first_response(3,depth=15),first_response(5),first_response(5,0)]
    curves = []
    for root in (3,5):
        for w in [F(1,32),F(1,8),F(1,2),F(1),F(3,2),F(2),F(4)]:
            curves.append(pack_node(root,w))
    for root in range(6):
        if root not in (3,5):
            curves.append(pack_node(root,F(1)))
    curves += [pack_node(5,F(24),512),pack_node(5,F(32),512),pack_node(5,F(1),leaf_field=0),
               pack_node(3,F(1),leaf_field=0),pack_node(5,F(2),horizon=F(3,4)),
               pack_node(5,F(1),root_field=0)]
    limits = first_crossing()
    side = side_cover()
    tests = [coefficient_test(r,p,q) for r,p,q in [(3,9,2),(3,9,4),(3,6,2),(5,33,2)]]
    assert tests[0]['identicallyZero']
    for test in tests[1:]:
        moment = moments[0 if test['root']==3 else 1]['leading'][str(test['mask'])]
        assert (test['firstTimeDegree']==moment['timeDegree']
                and test['coefficient']==moment['coeffByBondPower'][str(test['bondPower'])])
    return dict(model=dict(edges=RING,leaf=6,fields=FIELDS,readoutBitError='1/50',
                           threshold='1/100',budget=2,units=UNITS,T=str(T)),moments=moments,
                curves=curves,firstCrossing=limits,sideCover=side,coefficientTests=tests,
                susceptibility=[susceptibility(3,6,124),susceptibility(5,33,128)],audit=audit(),
                strongReadoutNumerator=str(ALPHA*strong_numerator(RING,FIELDS,5,6,T)),
                bridgeAudit=bridge_audit())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    args = parser.parse_args()
    result = json.loads(json.dumps(run()))
    if args.verify:
        saved = json.loads(DATA.read_text(encoding='utf-8'))
        # LAPACK basis choices can vary in degenerate subspaces. Exact output must agree.
        for data in (result,saved):
            del data['audit']['maxSpectralDifference']
            for row in data['audit']['cases']:
                del row['maxSpectralDifference']
        for current,previous in zip(result['bridgeAudit'],saved['bridgeAudit']):
            for check,old in zip(current['checks'],previous['checks']):
                for name in ('parityMaxDifference','sampledMaxAbsGap'):
                    assert abs(check.pop(name)-old.pop(name)) < 1e-10
        assert result == saved
        print('Verified moment identities, whole-window enclosures, threshold cover and audits.')
    else:
        DATA.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
        print(DATA.name)
