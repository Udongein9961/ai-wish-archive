"""Constrain the short-leaf bias change when simulating the early read from the late read."""
from fractions import Fraction as F
from math import ceil, floor

import numpy as np
from finite_readout import PHI, UNIT
from reference_experiment import point_box
from time_kernel import BIAS, KDEN, KernelProof, control_curve, propose


def reference(fields,laws):
    late=np.array(laws)@PHI
    targets=[]
    for h,f in enumerate(fields):
        a,ea=point_box(f,h,54)[1]
        b,eb=point_box(f,h,72)[1]
        targets.append((a+late[h,1]-b,ea+eb))
    return targets


def required_drift(fields,laws):
    """Dual bound for any terminal-to-early kernel, ignoring other early moments."""
    (a,ea),(b,eb)=reference(fields,laws)
    p,q=laws
    # If u_i is the probability of reporting a positive short leaf, then
    # lambda*q.u-p.u <= sum (lambda*q_i-p_i)_+. This holds for all kernels.
    candidates=[(lam*(1+b-eb)-(1+a+ea)-
                 2*sum(max(0,lam*y-x) for x,y in zip(p,q)))/(1+lam)
                for lam in [F(0),*(x/y for x,y in zip(p,q))]]
    return max(F(0),max(candidates))


def tune(fields,laws):
    curves=[control_curve(f,h) for h,f in enumerate(fields)]
    centers=[np.stack([net[i,:,k] for net,_ in curves]) for i,k in ((53,7),(54,0))]
    pads=[np.stack([pad[:,k] for _,pad in curves]) for k in (7,0)]
    proof=KernelProof(laws)
    targets=reference(fields,laws)
    def attempt(r):
        low=np.maximum.reduce([c+e-BIAS for c,e in zip(centers,pads)])
        high=np.minimum.reduce([c-e+BIAS for c,e in zip(centers,pads)])
        for h,(mid,err) in enumerate(targets):
            low[h,1]=max(low[h,1],ceil(UNIT*(mid+err))-r)
            high[h,1]=min(high[h,1],floor(UNIT*(mid-err))+r)
        if np.any(low>high):
            return None
        kernel=propose(proof.laws,(low+high)/(2*UNIT),(BIAS-(high-low)/2)/UNIT)
        if any(proof.error(kernel,c,e)>BIAS for c,e in zip(centers,pads)):
            return None
        early=(np.array(laws)@kernel.astype(object)@PHI)/KDEN
        actual=ceil(UNIT*max(abs(early[h,1]-mid)+err for h,(mid,err) in enumerate(targets)))
        return (actual,kernel) if actual<=r else None
    lo=floor(required_drift(fields,laws)*UNIT)//10**5-1
    hi=100000
    best=attempt(hi*10**5)
    assert best is not None
    while hi-lo>1:
        m=(lo+hi)//2
        candidate=attempt(m*10**5)
        if candidate is None:
            lo=m
        else:
            best=candidate
            hi=m
    return best
