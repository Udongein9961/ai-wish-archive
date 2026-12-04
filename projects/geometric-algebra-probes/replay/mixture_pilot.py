"""Gaussian design surrogate for selecting difficult physical alternatives."""
import numpy as np
from itertools import combinations
from math import erfc,sqrt

from long_leaf_oracle import nominal
from long_leaf_score import DELTA,ROUTE


def cdf(x):
    return np.fromiter((erfc(-v/sqrt(2))/2 for v in x),float,count=len(x))


def risk(shifts,weights,z,quad):
    weights = np.array(weights)
    ctrl,s = shifts[:,:2],shifts[:,2]
    a = weights[:,None]*np.exp(ctrl@z.T-np.sum(ctrl*ctrl,axis=1)[:,None]/2)
    base = a*np.exp(-s[:,None]**2/2)
    x = -1.65*np.ones(len(z))
    for _ in range(5):
        u = base*np.exp(-s[:,None]*x)
        x += np.log(u.sum(axis=0))*u.sum(axis=0)/(s@u)
    return quad@(cdf(x)+sum(ai*cdf(-x-si) for ai,si in zip(a,s)))/2


def scan():
    rho=.0088
    f=float(ROUTE)
    p0=nominal((DELTA,0),0)
    nodes,weights=np.polynomial.hermite.hermgauss(12)
    z=np.stack(np.meshgrid(nodes,nodes),axis=-1).reshape(-1,2)*sqrt(2)
    quad=np.outer(weights,weights).ravel()/np.pi
    rows=[(v,nominal((v,v),1)) for v in [.816,.825,.833,.84,.846,.85,.854,.858,.862,.86835]]
    best=(0,)
    for ba in [-.005,-.0044,-.0038]:
        p=p0+np.array([ba+rho,-.005,ba,0])
        states=[]; shifts=[]
        for v,q in rows:
            for late in [.0038,.0044,.005]:
                dif=q+np.array([late-rho,.005,late,0])-p
                cv=(p[3]-p[1]*p[2])/(1-p[2]**2)
                x=dif[0]*sqrt(f*1e6/(1-p[0]**2))
                y=dif[2]*sqrt((1-f)*1e6/(1-p[2]**2))
                s=-(dif[1]-cv*dif[2])*sqrt((1-f)*1e6/(1-p[1]**2-cv**2*(1-p[2]**2)))
                states.append((v,late));shifts.append((x,y,s))
        shifts=np.array(shifts)
        for i,j in combinations(range(len(shifts)),2):
            for w in [.25,.5,.75]:
                r=risk(shifts[[i,j]],[w,1-w],z,quad)
                best=max(best,(r,ba,states[i],states[j],w))
    return best


if __name__=='__main__':
    print(scan())
