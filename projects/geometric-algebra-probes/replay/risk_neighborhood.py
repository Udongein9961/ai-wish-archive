"""Continuous neighborhoods for discrete sign errors by changing conditioning order."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, comb, factorial, floor, lcm

import numpy as np

from correlation_certificate import interpolation_error
from finite_readout import binomial_risk
from joint_tile_certificate import GUARD_HI, GUARD_LO
from likelihood_plane_experiment import RHO, SHIFT, cutoff_function, guarded, released_bank
from likelihood_planes import risk_intervals
from long_leaf_oracle import PHI, sqrt_interval
from reference_readout import tiles
from rounded_probe_experiment import CERTIFIED_CUT, POINT, integer_cutoff
from split_weight_certificate import B, DELTA, NE, NL, UNIT


@lru_cache(None)
def restriction(n,lo,hi):
    """Bernstein controls on a subinterval via the probability generating function."""
    assert 0<=lo<=hi<=1
    den = lcm(lo.denominator,hi.denominator)
    a,b = int(den*lo),int(den*hi)
    def binomial(d,x):
        return [comb(d,i)*x**i*(den-x)**(d-i) for i in range(d+1)]
    rows = [np.convolve(np.array(binomial(n-i,a),object),np.array(binomial(i,b),object))
            for i in range(n+1)]
    assert all(sum(row)==den**n for row in rows)
    return np.stack(rows),den**n


def field_intervals(rect,h):
    indices = [min(6,floor(8*lo)) for lo,hi in rect]
    i,j = indices
    assert 0<=j<=i<=6
    index = i*(i+1)//2+j
    early,ep = tiles(DELTA,54)
    late,lp = tiles(DELTA,72)
    net = np.concatenate((early[index,h,1:2],late[index,h])).astype(object)
    pad = np.r_[ep[1],lp]+2
    for axis,((lo,hi),idx) in enumerate(zip(rect,indices)):
        base = F(idx,8)
        width = min(DELTA,F(idx+1,8))-base
        m,d = restriction(net.shape[-1]-1,(lo-base)/width,(hi-base)/width)
        net = ((m@net if axis==0 else net@m.T)+d//2)//d
    return [(F(int(a.min()-p),UNIT),F(int(a.max()+p),UNIT)) for a,p in zip(net,pad)]


def law(e,j,y,l):
    early = [(1-e)/2,(1+e)/2]
    late = [(1+int(x)*j+int(z)*y+int(w)*l)/4 for x,z,w in PHI]
    assert sum(late)==1 and min(early+late)>0
    return early,late


@lru_cache(None)
def cuts():
    old = integer_cutoff(POINT,CERTIFIED_CUT)
    bank = released_bank()
    assert all(ci>0 and ck<0 and cj<0 for (_,ci,_,ck,cj),_ in bank)
    return old,guarded(cutoff_function(bank,SHIFT),old)


@lru_cache(None)
def guard_crossing(ylo,yhi):
    """Coupled K counts bracket a guard edge with exactly this marginal tail difference."""
    total = F(0)
    for k in (GUARD_LO,GUARD_HI+1):
        left = binomial_risk(NL,(1+ylo)/2,k)[1]
        right = binomial_risk(NL,(1+yhi)/2,k)[0]
        total += left-right
    return ceil(UNIT*total)


def extreme(box,short,h):
    (elo,ehi),(jlo,jhi),(ylo,yhi),(llo,lhi) = box
    a,b = short
    assert -B<=a<=b<=B
    e = elo+max(-B,a-RHO) if h else ehi+min(B,b+RHO)
    j = jhi+B if h else jlo-B
    return e,j,ylo+a,yhi+b,llo-B,lhi+B


def bound_box(box,short,h,stride=40):
    e,j,ylo,yhi,low,high = extreme(box,short,h)
    y = yhi if h else ylo
    # All stochastic replacements are inside the four-atom simplex, including intermediate laws.
    assert max(abs(x) for x in box[1])+B+max(abs(ylo),abs(yhi))+max(abs(low),abs(high))<1
    nodes = [law(e,j,y,l) for l in (low,(low+high)/2,high)]
    interpolation = interpolation_error(nodes[0],low,high,(high-low)/2)['interpolationPadPico']
    crossing = guard_crossing(ylo,yhi)
    risks = [risk_intervals(nodes,fn,stride,[bool(h)]*3) for fn in cuts()]
    upper = [max(r[1] for r in row)+interpolation+pad for row,pad in zip(risks,(0,crossing))]
    return dict(upperPico=upper,cornerRisksPico=risks,longPadPico=interpolation,
                crossingPico=crossing,adverseParameters=list(map(str,(e,j,ylo,yhi,low,high))))


def guard_band_pad(y0,y1,width):
    """Uniform crossing probability for a band of means of fixed width sliding in [y0,y1]."""
    result = F(0)
    for k in (GUARD_LO,GUARD_HI+1):
        p = max((1+y0)/2,min(F(k-1,NL-1),(1+y1)/2))
        # The derivative of the binomial upper tail is n times this point mass.
        upper = binomial_risk(NL-1,p,k)[1]-binomial_risk(NL-1,p,k-1)[0]
        result += NL*width*upper/2
    return ceil(UNIT*result)


def cubic_weights(parts):
    # Each row gives a Bernstein control of the four cardinal cubic polynomials.
    cols = []
    knots = [F(i,3) for i in range(4)]
    for i,t in enumerate(knots):
        poly = [F(1)]
        for j,u in enumerate(knots):
            if j!=i:
                poly = [(a-u*b)/(t-u) for a,b in zip([0]+poly,poly+[0])]
        cols.append([sum(poly[z]*F(comb(r,z),comb(3,z)) for z in range(r+1)) for r in range(4)])
    controls = np.array(cols,dtype=object).T
    rows = []
    for i in range(parts):
        m,d = restriction(3,F(i,parts),F(i+1,parts))
        rows.extend((m@controls)/F(d))
    assert all(sum(row)==1 for row in rows)
    return rows


def bias_band(box,band,h,stride=40):
    lo,hi = band
    knot = RHO-B if h else B-RHO
    assert -B<=lo<hi<=B and not lo<knot<hi
    nodes = [bound_box(box,(b,b),h,stride) for b in [lo+(hi-lo)*i/3 for i in range(4)]]
    params = [list(map(F,r['adverseParameters'])) for r in (nodes[0],nodes[-1])]
    all_laws = [law(e,j,yhi if h else ylo,l) for e,j,ylo,yhi,a,b in params for l in (a,b)]
    e_moves = int(params[0][0]!=params[1][0])
    fisher = sum(F(NE*e_moves,4)/min(law_[0][i] for law_ in all_laws) for i in range(2))
    fisher += sum(F(NL,16)/min(law_[1][i] for law_ in all_laws) for i in range(4))
    # Fourth likelihood coefficient is an orthogonal sum over four distinct draws.
    # For equally spaced nodes the maximum of the normalized nodal product is 1/81.
    remainder = ceil(UNIT*sqrt_interval(fisher**4/factorial(4))[1]*(hi-lo)**4/162)
    width = box[2][1]-box[2][0]
    guard = guard_band_pad(params[0][2],params[1][3],width)
    weights = cubic_weights(16)
    upper = []
    for rule in (0,1):
        worst = max(sum(w*(r['cornerRisksPico'][rule][k][int(w>=0)]
                           +(1 if w>=0 else -1)*r['longPadPico']) for w,r in zip(row,nodes))
                    for k in range(3) for row in weights)
        upper.append(ceil(worst)+remainder+rule*guard)
    return dict(shortBias=list(map(str,band)),upperPico=upper,guardPico=guard,
                fisherUpper=str(fisher),remainderPico=remainder,nodes=nodes)
