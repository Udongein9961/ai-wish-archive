"""Bayes risk for a batch-level mixture on two fixed read quotas, with integer CDF bounds."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil,floor

import numpy as np

from hinge_lattice import SCALE,product
from long_leaf_oracle import B,DELTA,ODDS,PHI,UNIT,exp_interval,nominal,tilt,sqrt_interval
from offset_limits import log_ratio_bounds
from reference_experiment import point_box
from split_weight_experiment import mass_box
from leakage_box import SIX,model
from local_field_certificate import conditional_gap
from reference_readout import ATT


LOG = 2**42
PROB = 10**8
WEIGHT = 10**10


@lru_cache(None)
def point_bounds(pt,h):
    n,edges,g,probe = model(SIX,*pt,'both')
    values,err,_ = conditional_gap(n,edges,g,[i for i,w in enumerate(g) if w],F(9,4),72,
                                   [probe,1<<(n-2),1<<(n-1)],return_models=True,wide_precision=True)
    indices = [(54,1),(72,0),(72,1),(72,2)]
    boxes = [(F(int(values[h,t,j]),UNIT)*ATT[j],err*ATT[j]) for t,j in indices]
    for (m,r),(t,j) in zip(boxes,indices):
        old,rad = point_box(pt,h,t)[j]
        assert abs(m-old)+r<=rad and r<F(1,10**11)
    return boxes


def physical(rho,field,h,trim=F(0),*,odds=ODDS):
    pt = (field,field) if h else (DELTA,0)
    boxes = point_bounds(pt,h)
    spec = nominal(pt,h)
    assert all(abs(v-float(m))<=float(err)+1e-11 for v,(m,err) in zip(spec,boxes))
    sign = 2*h-1
    eta = F(1,10**9)
    (e,ee),(j,ej),(a,ea),_ = boxes
    ba = sign*(B-ea-2*eta-trim)
    be = ba-sign*(rho-ee-ea-4*eta)
    be = max(-B+ee+eta,min(B-ee-eta,be))
    pe = F(round((1+e+be)*10**12/2),10**12)
    early = [1-pe,pe]
    base = [odds if u==1 and s==1 else F(1) for u,s,l in PHI]
    late,_ = tilt(base,np.array([float(j+sign*(B-ej-2*eta)),float(a+ba)]))
    actual = [2*pe-1,*list(np.array(late)@PHI)]
    maxbias = max(abs(v-m)+r for v,(m,r) in zip(actual,boxes))
    drift = abs(actual[2]-a-actual[0]+e)+ea+ee
    assert maxbias<=B and drift<=rho
    assert late[1]*late[3]==odds*late[0]*late[2] and min(early+late)>0
    return (early,late),dict(field=list(map(str,pt)),biasUpperPico=ceil(UNIT*maxbias),
                             driftUpperPico=ceil(UNIT*drift),early=list(map(str,early)),late=list(map(str,late)))


def margins(law):
    early,late = law
    pa = late[2]+late[3]
    return early[1],pa,late[3]/pa,late[0]/(1-pa)


def log_coeff(p,q):
    early,late = [log_ratio_bounds([b,a]) for a,b in zip(p,q)]
    def diff(x,y):
        return x[0]-y[1],x[1]-y[0]
    ints = []
    for l,u in [early[0],diff(early[1],early[0]),late[1],diff(late[2],late[1]),diff(late[0],late[1])]:
        v = round((l+u)*LOG/2)
        assert max(abs(v-l*LOG),abs(v-u*LOG))<=1
        ints.append(v)
    return ints


@lru_cache(None)
def exp_table():
    scale = 10**16
    d = 4096
    l,u = exp_interval(F(1,d))
    grid = np.empty((2,21*d+1),dtype=np.int64)
    for start,end,step,a,b in ((0,-20*d,-1,1/u,1/l),(0,d,1,l,u)):
        lv=hv=scale
        for i in range(start,end+step,step):
            grid[:,i+20*d] = [lv//(scale//PROB),-(-hv//(scale//PROB))]
            lv,hv = lv*floor(scale*a)//scale,-(-hv*ceil(scale*b)//scale)
    return grid


def exponential(logs,upper):
    unit = LOG//4096
    ids = -((-logs)//unit) if upper else logs//unit
    t = exp_table()[int(upper)]
    values = t[np.clip(ids+20*4096,0,len(t)-1)]
    if upper:
        assert logs.max()<=LOG
    else:
        values = np.where(logs< -20*LOG,0,values)
    return values


def crossing(coeff,ne,nl,ii,kk):
    params = []
    for c in coeff:
        intercept = ne*c[0]+nl*c[2]+ii*c[1]+kk*c[3]
        assert c[4]+1 < -LOG//500
        params.append((intercept,c[4]))
    (m,s),(n,t) = params
    j = -(m.astype(float)+n)/(s+t)
    for _ in range(4):
        u,v = (m+s*j)/LOG,(n+t*j)/LOG
        w = 1/(1+np.exp(np.clip(v-u,-40,40)))
        j -= (np.logaddexp(u,v)-np.log(2))*LOG/(w*s+(1-w)*t)
    j = np.floor(j).astype(np.int64)
    assert j.min()>=0 and j.max()<nl
    # Four rounded terms give a uniform log error <= 4*(ne+nl)/LOG.
    err = 4*(ne+nl)
    lower = exponential(m+s*j-err,False)+exponential(n+t*j-err,False)
    upper = exponential(m+s*(j+1)+err,True)+exponential(n+t*(j+1)+err,True)
    assert lower.min()>=2*PROB*(1-F(6,10**4)) and upper.max()<=2*PROB*(1+F(6,10**4))
    return j


def mass(n,p):
    first,lo,hi,tail = mass_box(n,p)
    return first,np.asarray(lo,dtype=np.int64),np.asarray(hi,dtype=np.int64),tail


@lru_cache(maxsize=12)
def anchor(n,k,plus,minus):
    i,a,_,_ = mass(k,plus)
    j,b,_,_ = mass(n-k,minus)
    conv = product(a//1000,b//1000)
    cum = np.r_[0,np.cumsum(conv)]
    return i+j,cum,SCALE-int(cum[-1])


def interp_pad(n,plus,minus,stride):
    pq = min(plus*(1-plus),minus*(1-minus))
    curvature = (plus-minus)**2*F(22,7)/(4*(n-2)*pq)
    return ceil(SCALE*curvature*stride**2/8)


def at(row,js):
    offset,cum,lost = row
    l = cum[np.clip(js-offset+1,0,len(cum)-1)]
    return l,np.minimum(SCALE,l+lost)


def aligned(rows):
    left = min(o for o,*_ in rows)
    right = max(o+len(l) for o,l,*_ in rows)
    return left,[np.stack([np.pad(x,(o-left,right-o-len(x))) for x in (l,u)])
                 for o,l,u,_ in rows]


def evaluate(laws,ne,nl,stride=48):
    """Equal sign priors, with the two negative laws mixed in equal proportions."""
    if len(laws)!=3 or not (0<stride and stride*SCALE<2**62):
        raise ValueError("expected one positive law, two negative laws, and a safe integer stride")
    odds = set()
    for early,late in laws:
        if len(early)!=2 or len(late)!=4 or min(*early,*late)<=0 or sum(early)!=1 or sum(late)!=1:
            raise ValueError("expected normalized, strictly positive binary and four-atom laws")
        odds.add(late[1]*late[3]/(late[0]*late[2]))
    if len(odds)!=1:
        raise ValueError("reducing the full likelihood to three counts requires common odds")
    params = list(map(margins,laws))
    coeff = [log_coeff(laws[0],law) for law in laws[1:]]
    assert max(abs(v) for c in coeff for v in c)*4*(ne+nl)<2**62
    totals,tails,details = conditional_errors(params,ne,nl,stride,
                                             lambda i,k: crossing(coeff,ne,nl,i,k))
    lower,upper = ((2*totals[0][s]+totals[1][s]+totals[2][s])/4 for s in (0,1))
    # The computed crossing can mislabel at most j and j+1; residual LR gap <= .0006.
    pq = min(x*(1-x) for x in params[0][2:])
    atom = F(1,1)/sqrt_interval(F(8*nl)*pq/F(22,7))[0]
    regret = F(6,10**4)*atom
    return dict(riskPico=[floor(UNIT*(lower-regret)),ceil(UNIT*(upper+max(tails)))],
                cutoffRegretUpperPico=ceil(UNIT*regret),**details)


def conditional_errors(params,ne,nl,stride,cutoff,*,negative=None):
    """Return captured risk intervals, omitted tails and metadata for an integer cutoff.

    Decide negative when late joint-positive count <= cutoff(early+, late short+).
    The first law is positive and each remaining law is negative.
    """
    if not (0<stride and stride*SCALE<2**62):
        raise ValueError("unsafe interpolation stride")
    if negative is None:
        negative = [i>0 for i in range(len(params))]
    if len(negative)!=len(params):
        raise ValueError("each law needs an error direction")
    ms = [mass(ne,v[0]) for v in params]
    ps = [mass(nl,v[1]) for v in params]
    ie,we = aligned(ms)
    ik,wk = aligned(ps)
    ii = np.arange(ie,ie+we[0].shape[1])[None,:]
    end = ik+wk[0].shape[1]-1
    assert ik>0 and end<nl
    early_weights = [np.stack([el//10**6,-(-eu//10**6)]) for el,eu in we]
    assert all(int(w[1].sum())*PROB<2**62 for w in early_weights)
    totals = [[0,0] for _ in params]
    left_rows = [anchor(nl,ik,*v[2:]) for v in params]
    for left in range(ik,end,stride):
        right = min(end,left+stride)
        new = [anchor(nl,right,*v[2:]) for v in params]
        kk = np.arange(left,right+int(right==end))[:,None]
        js = cutoff(ii,kk)
        width = right-left
        for h,v in enumerate(params):
            pad = interp_pad(nl,*v[2:],width)
            u0,u1 = at(left_rows[h],js)
            v0,v1 = at(new[h],js)
            le = np.maximum(0,((right-kk)*u0+(kk-left)*v0)//width-pad)
            hi = np.minimum(SCALE,-(-((right-kk)*u1+(kk-left)*v1)//width)+pad)
            if negative[h]:
                le,hi = SCALE-hi,SCALE-le
            le,hi = le//(SCALE//PROB),-(-hi//(SCALE//PROB))
            el,eu = early_weights[h]
            # Sum integer dot products over early counts, then exact wide products over k.
            for side,values in enumerate((le@el,hi@eu)):
                weights = wk[h][side,kk[:,0]-ik]
                totals[h][side] += sum(int(p)*int(w) for p,w in zip(values,weights))
        left_rows = new
    den = PROB*WEIGHT*10**16
    tails = [F(a[3]+b[3],10**16) for a,b in zip(ms,ps)]
    details = dict(earlyCount=ne,lateCount=nl,interpolationStride=stride,strata=[ii.shape[1],end-ik+1],
                   conditionalPadUpperPico=ceil(F(max(interp_pad(nl,*v[2:],stride) for v in params)*UNIT,SCALE)))
    return [[F(v,den) for v in row] for row in totals],tails,details
