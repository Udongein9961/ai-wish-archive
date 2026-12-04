"""Conditional-binomial field certificate for two gates on fixed early/late quotas."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil,comb,floor,lcm

import numpy as np

from drift_score import DELTA,N
from finite_readout import UNIT,root_down
from hinge_readout import B
from offset_limits import exp_minus_upper
from split_weight_fourier import fourier_error
from long_leaf_score import ROUTE
from reference_readout import tiles
from time_risk import D,cdf


NE = 50360
NL = N-NE
GRID = 256
SCALE = 10**8


@lru_cache(None)
def control_net(e,a):
    late,lp = tiles(DELTA,72)
    early,ep = tiles(DELTA,54)
    den = lcm(e.denominator,a.denominator)
    ei,ai = int(den*e),int(den*a)
    assert (den+abs(ei)+abs(ai))*max(int(abs(late).max()),int(abs(early).max()))<2**62
    net = (den*late[:,:,0]+ai*late[:,:,1]-ei*early[:,:,1]+den//2)//den
    pad = 1+ceil(F(den*int(lp[0])+abs(ai)*int(lp[1])+abs(ei)*int(ep[1]),den))
    return net,pad


@lru_cache(None)
def joint_cells(e,a,b,depth,h,tile_ids=None):
    raw = [control_net(e,w) for w in (a,b)]
    net = np.stack([(1-2*h)*n[:,h] for n,p in raw],axis=1)
    if tile_ids is not None:
        net = net[list(tile_ids)]
    pad = np.array([p for n,p in raw])
    degree = net.shape[-1]-1
    den = 2**degree
    left = np.array([[comb(i,j)*2**(degree-i) if j<=i else 0 for j in range(degree+1)]
                     for i in range(degree+1)])
    assert den*(int(abs(net).max())+depth+1)<2**62
    survivors = []
    def discard(net,d):
        low = net.min(axis=(-2,-1))-pad-d
        high = net.max(axis=(-2,-1))+pad+d
        order = np.argsort(high[:,0])
        idx = np.searchsorted(high[order,0],low[:,0],side='left')
        prefix = np.r_[2**62,np.minimum.accumulate(high[order,1])]
        keep = prefix[idx]>low[:,1]
        return net[keep],low[keep]
    def children_of(net):
        children = []
        for u in (left,left[::-1,::-1]):
            half = (u@net+den//2)//den
            for v in (left,left[::-1,::-1]):
                children.append((half@v.T+den//2)//den)
        return np.concatenate(children)
    stop = min(4,depth)
    for d in range(stop+1):
        net,low = discard(net,d)
        survivors.append(len(net))
        if d<stop:
            net = children_of(net)
    if depth==stop:
        return prune(low),survivors
    # Each subtree can be bounded separately, keeping peak allocation small.
    leaves = []
    for start in range(0,len(net),32):
        part = net[start:start+32]
        for d in range(stop+1,depth+1):
            part,low = discard(children_of(part),d)
        leaves.append(prune(low))
    return prune(np.vstack(leaves)),survivors


def frontier(e,a,b,k,rho,h,depth,*,bias_slices=96,quantum=100000,tile_ids=None):
    """Lower signed margins before the common cut. Keep only nondominated boxes."""
    assert a>=b>=0 and e>=0 and 0<=rho<=2*B
    # On the omitted segment both gates move in the favorable direction.
    left = -B if h==0 else rho-B
    right = B-rho if h==0 else B
    edges = [left+(right-left)*F(i,bias_slices) for i in range(bias_slices+1)]
    cells,_ = joint_cells(e,a,b,depth,h,tile_ids)
    pairs = []
    for l,r in zip(edges,edges[1:]):
        sides = []
        for col,(weight,offset) in enumerate(((a,0),(b,(a-b)*k))):
            if h==0:
                shift = min(weight*x-e*min(B,x+rho) for x in (l,r))-B+offset
            else:
                shift = min(e*max(-B,x-rho)-weight*x for x in (l,r))-B-offset
            values = cells[:,col]+floor(UNIT*shift)
            sides.append((values//quantum)*quantum)
        # Prune each bias slice before merging all slices.
        pairs.append(prune(np.column_stack(sides)))
    return prune(np.vstack(pairs))


def prune(x):
    x = x[np.lexsort((x[:,1],x[:,0]))]
    return x[np.r_[True,x[1:,1]<np.minimum.accumulate(x[:-1,1])]]


@lru_cache(None)
def caps():
    def interval(tick,j):
        net,p = tiles(DELTA,tick)
        return (F(int(net[:,:,j].min())-int(p[j]),UNIT)-B,
                F(int(net[:,:,j].max())+int(p[j]),UNIT)+B)
    j,a,l,early = interval(72,0),interval(72,1),interval(72,2),interval(54,1)
    av,jv = max(map(abs,a)),max(map(abs,j))
    vmin = 1-av*av
    slo = l[0]-av*jv
    shi = (l[1]+av*jv)/vmin
    cond = (jv+max(map(abs,l)))/(1-av)
    assert slo>0 and cond<1
    return vmin,slo,shi,cond,early


@lru_cache(None)
def normal_table_up():
    limit = 6*D
    return np.array([ceil(F(cdf(-i)[1]*SCALE,UNIT)) for i in range(-limit,limit+1)])


@lru_cache(None)
def outer(nl,vmin=None):
    if vmin is None:
        vmin,*_ = caps()
    eps = F(4748,10000)/root_down(nl*vmin**3)
    ys = np.arange(-6*GRID,6*GRID+1)
    survival = []
    bounds = [exp_minus_upper(vmin*i*i/2) for i in range(7)]
    for j in ys:
        upper = F(cdf(-int(j)*(D//GRID))[1],UNIT)+eps
        if j>=0:
            upper = min(upper,bounds[j//GRID])
        survival.append(ceil(SCALE*min(1,upper)))
    survival = np.minimum.accumulate(survival)
    masses = np.r_[SCALE,survival[:-1]]-survival
    assert int(masses.sum())+int(survival[-1])==SCALE
    return ys,masses,int(survival[-1])


def setup(e,a,b,lo=NE,hi=NE,*,region=None):
    vmin,sl,sh,cond,early = caps() if region is None else region
    ne,nl = lo,N-hi
    v0 = (1-cond**2)/(N-lo)+e*e*(1-max(map(abs,early))**2)/hi
    emin = max(0,early[0],-early[1])
    v1 = max(F(1,N-i)+e*e*(1-emin*emin)/i for i in (lo,hi))
    sd0 = floor(UNIT*root_down(v0))
    sd1 = ceil(UNIT*root_down(v1))+1
    be = F(5606,10000)*(F(1,nl**2)+abs(e)**3/ne**2)/(v0*root_down(v0))
    ys,masses,rest = outer(nl,vmin)
    shifts = []
    for lower,upper in ((sl,sl),(sh,sh),(sl,sh)):
        pair = []
        for w in (a,b):
            assert w+sl>=0
            low = floor(UNIT*(w+lower)*root_down(vmin/(N-lo)))
            high = ceil(UNIT*(w+upper)/root_down(F(nl)))
            pair.append(-((-ys*np.where(ys>=0,high,low))//GRID))
        shifts.append(np.stack(pair))
    fourier = fourier_error(e,N,lo,hi,ROUTE,cond,max(map(abs,early)),v0,v1)
    return sd0,sd1,ceil(UNIT*be),shifts,masses,rest,fourier


@lru_cache(None)
def refined_normal_table(scale):
    # Linear interpolation of outward endpoint values. |Phi''| <= 1.
    base = normal_table_up()
    i = np.arange((len(base)-1)*scale)
    q,r = i//scale,i%scale
    pad = ceil(F(SCALE,8*D**2))
    inner = -(-((scale-r)*base[q]+r*base[q+1])//scale)+pad
    return np.r_[np.minimum(SCALE,inner),base[-1]]


def bound(front,h,cut,setting,*,middle=None,refinement=1):
    sd0,sd1,be,shifts,masses,rest,fourier = setting
    table = normal_table_up() if refinement==1 else refined_normal_table(refinement)
    grid_d = D*refinement
    if middle is not None:
        weight,depression = middle
        if not (0<=weight<=1 and depression>=0):
            raise ValueError("middle gate requires a convex weight and nonnegative depression")
        num,den = weight.numerator,weight.denominator
        adjust = ceil((1-2*h)*depression*UNIT)
    def evaluate(pairs):
        values = []
        for start in range(0,len(pairs),32):
            signed = pairs[start:start+32,:,None]+(2*h-1)*cut
            def gap(shift):
                g = signed-shift
                primary = np.minimum(g[:,0],g[:,1]) if h==0 else np.maximum(g[:,0],g[:,1])
                if middle is None:
                    return primary
                assert den*int(np.abs(g).max())<2**62
                third = (num*g[:,0]+(den-num)*g[:,1])//den-adjust
                return np.minimum(primary,third) if h==0 else np.maximum(primary,third)
            broad = gap(shifts[2])
            row = np.zeros(len(broad),dtype=np.int64)
            ok = broad.min(axis=1)>=0
            # The normal upper tail for a positive gap is convex in the
            # single unknown regression coefficient.
            if ok.any():
                scores = []
                for sh in shifts[:2]:
                    z = gap(sh)[ok]*grid_d//sd1
                    scores.append(table[np.clip(z,0,6*grid_d)+6*grid_d]@masses)
                row[ok] = np.maximum(*scores)
            if (~ok).any():
                g = broad[~ok]
                z = g*grid_d//np.where(g>=0,sd1,sd0)
                prob = np.where(z< -6*grid_d,SCALE,table[np.clip(z,-6*grid_d,6*grid_d)+6*grid_d])
                row[~ok] = prob@masses
            values.extend(row.tolist())
        return np.array(values)
    # Interval boxes on the ordered Pareto frontier bound every enclosed pair.
    blocks = [(i,min(i+63,len(front)-1)) for i in range(0,len(front),64)]
    worst = int(evaluate(front[::64]).max())
    while blocks:
        boxes = np.array([(front[i,0],front[j,1]) for i,j in blocks])
        vals = evaluate(boxes)
        pending = []
        for (i,j),v in zip(blocks,vals):
            if i==j:
                worst = max(worst,int(v))
            elif v>worst:
                mid = (i+j)//2
                pending.extend(((i,mid),(mid+1,j)))
        blocks = pending
    return (ceil(F(UNIT*(worst+rest*SCALE),SCALE*SCALE))
            +min(be,fourier['errorPico'])+fourier['routeTailUpperPico'])


def certify(e,a,b,k,rho,depth,spread=0,cut=None):
    fronts = [frontier(e,a,b,k,rho,h,depth) for h in (0,1)]
    setting = setup(e,a,b,NE-spread,NE+spread)
    def tails(c):
        return [bound(front,h,c,setting) for h,front in enumerate(fronts)]
    if cut is None:
        lo,hi = 0,UNIT//20
        while hi-lo>1000:
            mid = (lo+hi)//2
            p,n = tails(mid)
            if p<n:
                lo=mid
            else:
                hi=mid
        cut = min((lo,hi),key=lambda c:max(tails(c)))
    return dict(cutPico=cut,riskUpperPico=tails(cut),frontCounts=list(map(len,fronts)),
                conditionalBEUpperPico=setting[2],conditionalFourier=setting[-1],
                earlyRange=[NE-spread,NE+spread])
