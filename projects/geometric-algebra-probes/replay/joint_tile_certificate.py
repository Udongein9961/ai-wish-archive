"""Enclose both rules directly in the independent early/short counts and conditional joint count."""
from fractions import Fraction as F
from functools import lru_cache
from heapq import heappop,heappush
from math import ceil,comb,floor

import numpy as np

from likelihood_plane_experiment import RHO,SHIFT,cutoff_function,released_bank
from guarded_field_certificate import threshold_lines
from long_leaf_oracle import sqrt_interval
from offset_limits import exp_minus_upper
from rounded_probe_experiment import CERTIFIED_CUT,POINT,gates,integer_cutoff
from split_weight_certificate import B,DELTA,NE,NL,UNIT,refined_normal_table,setup,tiles
from time_risk import D,cdf


Q = 100000
BINT = int(B*UNIT)
CUTOFF = UNIT//20
GUARD_LO,GUARD_HI = ceil(F(1021*NL,2000)),floor(F(1031*NL,2000))


@lru_cache(None)
def reference_normal():
    grid = np.arange(-6*D,6*D+1)
    low,high = np.array([cdf(int(i)) for i in grid]).T
    return grid,np.maximum.accumulate(low),np.minimum.accumulate(high[::-1])[::-1]


def quantile_boxes(n,cap,steps):
    """Uniform latent probability bins; the actual binomial quantile is enclosed at both ends."""
    grid,normal_low,normal_high = reference_normal()
    assert D%steps==0 and 0<=cap<1
    endpoints = sorted({0,Q}|{int(x)*Q//UNIT for x in normal_low[::D//steps]})
    probs = np.array(endpoints)
    v = 1-cap**2
    eps = ceil(UNIT*F(475,1000)/(sqrt_interval(n*v**3)[0]))
    zl = np.searchsorted(normal_high,probs[:-1]*(UNIT//Q)-eps,side='right')-1
    zh = np.searchsorted(normal_low,probs[1:]*(UNIT//Q)+eps)
    sd_min = sqrt_interval(v/n)[0]
    sd_max = sqrt_interval(F(1,n))[1]
    radius = ceil(6*sd_max*UNIT)
    lower = [max(-radius,floor(UNIT*int(grid[i])*(sd_max if grid[i]<0 else sd_min)/D))
             if i>=0 else -radius for i in zl]
    upper = [min(radius,ceil(UNIT*int(grid[i])*(sd_max if grid[i]>=0 else sd_min)/D))
             if i<len(grid) else radius for i in zh]
    return np.array(lower),np.array(upper),np.diff(probs)


class JointBound:
    def __init__(self,steps=8):
        self.old = integer_cutoff(POINT,CERTIFIED_CUT)
        # Moment caps are verified for every root before evaluating any box.
        self.early_cap,self.short_cap,self.cond_cap = F('.25'),F('.2'),F('.08')
        self.egrid = quantile_boxes(NE,self.early_cap,steps)
        self.ygrid = quantile_boxes(NL,self.short_cap,steps)
        self.table = refined_normal_table(4)
        self.sdlo = floor(UNIT*sqrt_interval((1-self.cond_cap**2)/NL)[0])
        self.sdhi = ceil(UNIT*sqrt_interval(F(1,NL))[1])
        self.pad = ceil(UNIT*(F('.5606')/sqrt_interval(NL*(1-self.cond_cap**2)**3)[0]
                              +4*exp_minus_upper(F(18))))
        inner = cutoff_function(released_bank(),SHIFT)
        self.i0 = floor(NE*(1-self.early_cap-F('.028'))/2)-2
        last = ceil(NE*(1+self.early_cap+F('.028'))/2)+2
        # Only construct the early count rows touched on the physical tiles (all early means negative).
        last = min(last,ceil(NE*(1-F('.1')+F('.028'))/2)+2)
        self.lookup = np.empty((last-self.i0+1,GUARD_HI-GUARD_LO+1),dtype=np.int32)
        ks = np.arange(GUARD_LO,GUARD_HI+1)[None,:]
        for start in range(0,len(self.lookup),64):
            stop = min(len(self.lookup),start+64)
            idx = np.arange(start+self.i0,stop+self.i0)[:,None]
            val = inner(idx,ks)
            assert np.max(np.abs(val))<2**31
            self.lookup[start:stop] = val

    def check_caps(self,low,high):
        e,j,y,l = [F(max(abs(int(a)),abs(int(b))),UNIT)+B for a,b in zip(low,high)]
        assert e<=self.early_cap and F(int(high[0]),UNIT)+B<=F('-.1') and y<=self.short_cap
        assert (j+l)/(1-y)<=self.cond_cap
        slo = F(int(low[3]),UNIT)-B-j*y
        shi = (F(int(high[3]),UNIT)+B+j*y)/(1-y*y)
        assert 0<slo and shi<F('.05')
        return floor(10**6*slo),ceil(10**6*shi)

    def extrema(self,i,k0,k1,h):
        """Exact worst cutoff in a rectangle. Monotonic within each of the three k intervals."""
        k = k1 if h else k0
        old = self.old(i,k)
        outside_low = k0<GUARD_LO
        outside_high = k1>GUARD_HI
        in_band = (k0<=GUARD_HI)&(k1>=GUARD_LO)
        # For the old rule select the farthest adverse legal outside count.
        ko = (np.where(outside_high,k1,np.minimum(k1,GUARD_LO-1)) if h else
              np.where(outside_low,k0,np.maximum(k0,GUARD_HI+1)))
        outer = self.old(i,ko)
        inner = self.lookup[i-self.i0,np.clip(k,GUARD_LO,GUARD_HI)-GUARD_LO]
        sentinel = NL+1 if h else -1
        combine = np.minimum if h else np.maximum
        guarded = combine(np.where(outside_low|outside_high,outer,sentinel),np.where(in_band,inner,sentinel))
        return old,guarded

    def risk(self,low,high,bias,h,srange):
        left,right = bias
        rho = int(RHO*UNIT)
        em = low[0]+max(-BINT,left-rho) if h else high[0]+min(BINT,right+rho)
        jm = high[1]+BINT if h else low[1]-BINT
        de0,de1,ew = self.egrid
        dy0,dy1,yw = self.ygrid
        # Round count bounds outward (the additional fraction of one count is safe).
        if h:
            i = (NE*(UNIT+em+de0)//(2*UNIT))[:,None]
        else:
            i = (-(-NE*(UNIT+em+de1)//(2*UNIT)))[:,None]
        assert self.i0<=i.min() and i.max()<self.i0+len(self.lookup)
        k0 = (NL*(UNIT+low[2]+left+dy0)//(2*UNIT))[None,:]
        k1 = (-(-NL*(UNIT+high[2]+right+dy1)//(2*UNIT)))[None,:]
        s0,s1 = srange
        if h:
            mean = jm-(-np.where(dy1>=0,s1,s0)*dy1//10**6)
        else:
            mean = jm+np.where(dy0>=0,s0,s1)*dy0//10**6
        scores = []
        for cut in self.extrema(i,k0,k1,h):
            gap = ((2*(cut+1)-NL)*UNIT//NL-mean if h else
                   mean+((NL-2*cut)*UNIT//NL))
            z = gap*(4*D)//np.where(gap>=0,self.sdhi,self.sdlo)
            prob = np.where(z< -24*D,10**8,self.table[np.clip(z,-24*D,24*D)+24*D])
            total = int(ew@(prob@yw))
            scores.append(min(UNIT,-(-UNIT*total//(Q*Q*10**8))+self.pad))
        return tuple(scores)

    def box(self,net,pad,bias,h,srange):
        return self.risk(*bounds(net,pad),bias,h,srange)


class ProjectedBound:
    """Condition on K only, enclosing the remaining joint-minus-early fluctuation."""
    check_caps = JointBound.check_caps
    early_cap,short_cap,cond_cap = F('.25'),F('.2'),F('.08')
    scale = 10**7

    def __init__(self,steps=64,*,early_bins=False):
        self.dy0,self.dy1,self.mass = quantile_boxes(NL,self.short_cap,steps)
        self.table = refined_normal_table(8)
        self.tail = ceil(4*UNIT*exp_minus_upper(F(18)))
        self.re = ceil(6*UNIT/sqrt_interval(NE)[0])
        self.early_bins = early_bins
        if early_bins:
            self.de0,self.de1,self.emass = quantile_boxes(NE,self.early_cap,steps)
            self.res_sdlo = floor(UNIT*sqrt_interval((1-self.cond_cap**2)/NL)[0])
            self.res_sdhi = ceil(UNIT*sqrt_interval(F(1,NL))[1])
            self.res_pad = ceil(UNIT*F('.5606')/sqrt_interval(NL*(1-self.cond_cap**2)**3)[0])
        e,a,m,b,k1,_,k,_ = gates(POINT)
        cut = F(CERTIFIED_CUT,UNIT)
        old = [(cut-offset,e,-w) for w,offset in ((a,0),(m,(a-m)*k1),(b,(a-b)*k))]
        lines = old+threshold_lines(released_bank(),SHIFT)
        assert all(0<early<1 and -1<short<0 for c,early,short in lines)
        self.c = np.array([round(c*UNIT) for c,early,short in lines])
        self.e = np.array([round(early*self.scale) for c,early,short in lines])
        self.w = np.array([round(short*self.scale) for c,early,short in lines])
        self.refs = []
        for ref in map(F,('.059','.055','.063','.067','.071')):
            sdlo,sdhi,be,_,_,_,four = setup(ref,0,0)
            assert four['routeTailUpperPico']==0
            self.refs.append((int(ref*self.scale),sdlo,sdhi,min(be,four['errorPico'])))

    def box(self,net,pad,bias,h,srange):
        sign = 1-2*h
        scale = self.scale
        left,right = bias
        rho = int(RHO*UNIT)
        e,w = self.e,self.w
        # Signed polynomial margins share the same two field coordinates.
        prod = e[:,None,None]*net[0]+w[:,None,None]*net[2]
        margin = (sign*(net[1]-prod//scale)).min(axis=(1,2))-sign*self.c
        # Both rounded slopes together cost <= 1/scale on observed signs in [-1,1].
        slope_pad = -(-(e*pad[0]-w*pad[2])//scale)
        margin -= pad[1]+slope_pad+3+UNIT//scale
        # All calibration extrema of each affine gate occur at an endpoint or a clamp knot.
        knot = BINT-rho if not h else rho-BINT
        cal = []
        for b in {left,right,max(left,min(knot,right))}:
            eb = min(BINT,b+rho) if not h else max(-BINT,b-rho)
            cal.append((-sign*(e*eb+w*b))//scale-BINT)
        margin += np.minimum.reduce(cal)
        dy = self.dy1 if h else self.dy0
        s = np.where(sign*dy>=0,srange[0],srange[1])*(scale//10**6)
        gaps = margin[:,None]+(sign*(s-w[:,None])*dy)//scale
        low,high = bounds(net,pad)
        miny = low[2]+left+self.dy0
        maxy = high[2]+right+self.dy1
        inside = (maxy>=21*(UNIT//1000))&(miny<=31*(UNIT//1000))
        outside = (miny<21*(UNIT//1000))|(maxy>31*(UNIT//1000))
        def tail(g,sdlo,sdhi,err):
            z = g*(8*D)//np.where(g>=0,sdhi,sdlo)
            val = np.where(z< -48*D,10**8,self.table[np.clip(z,-48*D,48*D)+48*D])
            return val*(UNIT//10**8)+err
        reduce_rows = np.max if h else np.min
        old = None
        inner = np.full(len(dy),UNIT,dtype=np.int64)
        for ref,sdlo,sdhi,err in self.refs:
            if old is None:
                assert (e[:3]==ref).all()
                old = tail(reduce_rows(gaps[:3],axis=0),sdlo,sdhi,err)
            loss = -(-np.abs(e[3:]-ref)*self.re//scale)
            proxy = reduce_rows(gaps[3:]-loss[:,None],axis=0)
            inner = np.minimum(inner,tail(proxy,sdlo,sdhi,err))
        hybrid = np.maximum(np.where(inside,inner,0),np.where(outside,old,0))
        scores = tuple(min(UNIT,-(-int(v@self.mass)//Q)+self.tail) for v in (old,hybrid))
        if not self.early_bins or h:
            return scores
        # The minimum signed margin over gates is concave in the early fluctuation.
        # Linear interpolation between lower endpoint bounds gives another lower bound.
        width = UNIT//250
        points = np.arange(self.de1.min()//width,self.de1.max()//width+2)*width
        col = (self.de1-points[0])//width
        frac = ((self.de1-points[0])%width)[:,None]
        certs = []
        for section in (slice(3),slice(3,None)):
            cols = (gaps[section,None,:]-(e[section,None,None]*points[None,:,None]+scale-1)//scale).min(axis=0)
            diff = np.diff(cols,axis=0)
            assert int(np.abs(diff).max())*width<2**62
            g = cols[col]+diff[col]*frac//width
            # Scale down before the two integer probability sums.
            certs.append(tail(g,self.res_sdlo,self.res_sdhi,0)//(UNIT//10**8))
        old,inner = certs
        guard = np.maximum(np.where(inside,inner,0),np.where(outside,old,0))
        return tuple(min(sc,-(-UNIT*int(self.emass@(p@self.mass))//(Q*Q*10**8))+self.res_pad+self.tail)
                     for sc,p in zip(scores,(old,guard)))


def bounds(net,pad):
    return net.min(axis=(-2,-1))-pad,net.max(axis=(-2,-1))+pad


@lru_cache(None)
def split_matrix(d):
    return np.array([[comb(i,j)*2**(d-i) if j<=i else 0 for j in range(d+1)]
                     for i in range(d+1)])


def split_field(net,axis):
    d = net.shape[-1]-1
    left = split_matrix(d)
    assert 2**d*int(np.abs(net).max())<2**62
    return [((m@net if axis==0 else net@m.T)+2**(d-1))//2**d for m in (left,left[::-1,::-1])]


def tile_proof(engine,net,pad,h,budget):
    """Best-first bisection, retaining a valid upper bound on every live leaf."""
    srange = engine.check_caps(*bounds(net,pad))
    rootbias = (-BINT,BINT)
    scores = engine.box(net,pad,rootbias,h,srange)
    queue = [(-max(scores),0,net,pad,rootbias,scores)]
    count = 1
    while count+2<=budget and -queue[0][0]>=CUTOFF:
        _,_,parent,pr,bias,old = heappop(queue)
        # Control-net adjacent differences bound directional variation after scaling by the degree.
        weight = np.array([.075,1.,.31,0.])
        variation = [float(weight@np.abs(np.diff(parent,axis=axis)).max(axis=(-2,-1)))*(parent.shape[-1]-1)
                     for axis in (-2,-1)]
        left,right = bias
        axis = int(np.argmax([*variation,.31*(right-left)]))
        if axis==2:
            mid = (left+right)//2
            kids = [(parent,pr,(left,mid)),(parent,pr,(mid,right))]
        else:
            kids = [(child,pr+1,bias) for child in split_field(parent,axis)]
        for child,child_pad,by in kids:
            raw = engine.box(child,child_pad,by,h,srange)
            sc = tuple(min(x,y) for x,y in zip(old,raw))
            heappush(queue,(-max(sc),count,child,child_pad,by,sc))
            count+=1
    return dict(nodes=count,rootPico=list(scores),upperPico=[max(row[-1][i] for row in queue) for i in (0,1)])
