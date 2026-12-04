"""Gaussian design-only search for difficult priors on fixed negative diagonal fields."""
from functools import lru_cache
from math import erfc,sqrt

import numpy as np

from long_leaf_oracle import DELTA,PHI,nominal,tilt
from split_weight_certificate import NE,NL
from fractions import Fraction as F


def search(rho=.00888):
    odds = F('1.10868')
    p = nominal((DELTA,0),0)+np.array([rho-.005,-.005,-.005,0])
    base = [odds if j==s==1 else F(1) for j,s,_ in PHI]
    late,_ = tilt(base,p[1:3])
    p[3] = float(np.array(late)@PHI[:,2])
    reg = (p[3]-p[1]*p[2])/(1-p[2]**2)
    dev = sqrt(1-p[1]**2-reg**2*(1-p[2]**2))
    fields = [F(i,1000) for i in range(820,869)]+[DELTA]
    shifts = []
    for field in fields:
        d = nominal((field,field),1)+np.array([.005-rho,.005,.005,0])-p
        shifts.append((d[0]*sqrt(NE/(1-p[0]**2)),d[2]*sqrt(NL/(1-p[2]**2)),
                       -(d[1]-reg*d[2])*sqrt(NL)/dev))
    shifts = np.array(shifts)
    nodes,weights = np.polynomial.hermite.hermgauss(28)
    z = np.stack(np.meshgrid(nodes,nodes),axis=-1).reshape(-1,2)*sqrt(2)
    mass = np.outer(weights,weights).ravel()/np.pi
    xy,s = shifts[:,:2],shifts[:,2,None]
    a = np.exp(xy@z.T-np.sum(xy*xy,axis=1)[:,None]/2)
    logb = np.log(a)-s*s/2
    xs = np.arange(-10000,10001)/1000
    cdf = np.array([erfc(-x/sqrt(2))/2 for x in xs])
    def errors(prob):
        ix = np.flatnonzero(prob>0)
        loga = logb[ix]+np.log(prob[ix,None])
        x = np.full(len(z),-1.65)
        for _ in range(6):
            u = np.exp(loga-s[ix]*x)
            v = u.sum(axis=0)
            x += np.log(v)*v/(s[ix]*u).sum(axis=0)
        pos = mass@np.interp(x,xs,cdf)
        neg = (a*np.interp(-x-s,xs,cdf))@mass
        return (pos+prob@neg)/2,neg
    # Transfer mass between the most and least difficult active alternatives.
    p0 = np.zeros(len(s))
    p0[fields.index(F('.849'))] = p0[fields.index(F('.860'))] = .5
    prob = p0.copy()
    for _ in range(180):
        value,neg = errors(prob)
        to = int(np.argmax(neg))
        active = np.flatnonzero(prob>0)
        src = active[np.argmin(neg[active])]
        if neg[to]-neg[src]<2e-7:
            break
        amount = prob[src]
        for _ in range(32):
            trial = prob.copy()
            trial[src]-=amount
            trial[to]+=amount
            if errors(trial)[0]>value:
                break
            amount/=2
        else:
            break
        prob = trial
    # A two-point support can be checked independently with a scalar search.
    active = np.argsort(prob)[-6:]
    @lru_cache(None)
    def pair(i,j,w):
        test = np.zeros_like(prob)
        test[i],test[j] = w/100,1-w/100
        return float(errors(test)[0])
    candidates = []
    for i in active:
        for j in active:
            if i>=j:
                continue
            start = max(range(5,100,5),key=lambda w:pair(i,j,w))
            w = max(range(max(1,start-4),min(99,start+4)+1),key=lambda w:pair(i,j,w))
            candidates.append((pair(i,j,w),str(fields[i]),str(fields[j]),w))
    return dict(initial=float(errors(p0)[0]),mixture=float(errors(prob)[0]),
                support=[(str(v),round(float(w),6)) for v,w in zip(fields,prob) if w>1e-8],
                pair=max(candidates))


if __name__=='__main__':
    print(search())
