"""Screen three-slope count rules using spectral field points and adverse calibrations."""
from functools import lru_cache
from math import erfc, sqrt

import numpy as np

from long_leaf_oracle import nominal
from split_weight_certificate import NE, NL
from split_weight_search import grid


def screen(rho, starts=None):
    # Explicitly include the batch-mixture witnesses as well as the wider field grid.
    laws = [np.vstack((rows,[nominal((v,v),h)[:3] for v in (.849,.8545,.860)]))
            for h,rows in enumerate(grid())]
    bias = np.unique(np.r_[np.linspace(-.005,.005,13),rho-.005,.005-rho])
    x = np.linspace(-8,8,1601)
    cdf = np.array([erfc(-t/sqrt(2))/2 for t in x])
    points = []
    for h,rows in enumerate(laws):
        be = np.maximum(-.005,bias-rho) if h else np.minimum(.005,bias+rho)
        early = (rows[:,0,None]+be).ravel()
        joint = np.repeat(rows[:,1]+(.005 if h else -.005),len(bias))
        y = (rows[:,2,None]+bias).ravel()
        points.append((early,joint,y,np.sqrt((1-y*y)/NL)))

    @lru_cache(None)
    def hinge(h,k):
        _,_,y,sd = points[h]
        z = (y-k/100000)/sd
        frac = np.interp(z,x,cdf)
        return (y-k/100000)*frac+sd*np.exp(-z*z/2)/sqrt(2*np.pi),frac

    @lru_cache(None)
    def merit(point):
        ei,ai,mi,bi,k1,k2 = point
        if not (25<=ei<=100 and 0<=bi<=mi<=ai<=300 and 1800<=k1<=k2<=4500):
            return -1.,0
        e,a,m,b = np.array([ei,ai,mi,bi])/1000
        bounds = []
        for h,(early,joint,y,sd) in enumerate(points):
            h1,f1 = hinge(h,k1)
            h2,f2 = hinge(h,k2)
            slope = a-(a-m)*f1-(m-b)*f2
            mean = joint-e*early+a*y-(a-m)*h1-(m-b)*h2
            # Nominal regression only for ranking. The full certificate includes all covariances.
            dev = np.sqrt(e*e*(1-early**2)/NE+(1+slope**2+.042*slope)/NL)
            bounds.append(np.max(mean+1.645*dev) if h else np.min(mean-1.645*dev))
        return bounds[0]-bounds[1],round(sum(bounds)*10**12/2)

    starts = starts or [(59,104,55,6,2540,2720),(59,125,54,5,2480,2820),
                        (59,104,55,6,2630,2630)]
    results = []
    for point in starts:
        for steps in [(4,12,8,4,55,55),(2,6,4,2,24,24),(1,2,2,1,7,7),(1,1,1,1,2,2)]:
            while True:
                candidates = [point]
                for j,step in enumerate(steps):
                    for sign in (-1,1):
                        other = list(point)
                        other[j]+=step*sign
                        candidates.append(tuple(other))
                best = max(candidates,key=merit)
                if best==point:
                    break
                point = best
        results.append((merit(point),point))
    return max(results)


def conditional_screen(rho):
    """Refine the candidate on adverse bias segments by integrating conditional Gaussian tails."""
    laws = [(0,nominal((.86835,0),0)[:3][None,:]),
            (1,np.array([nominal((v,v),1)[:3] for v in
                         np.unique(np.r_[np.linspace(.73,.86835,130),.849,.8545,.86])]))]
    data = []
    for h,rows in laws:
        bias = np.linspace(rho-.005,.005,19) if h else np.linspace(-.005,.005-rho,19)
        early = (rows[:,0,None]+bias+(1-2*h)*rho).ravel()
        joint = np.repeat(rows[:,1]+(2*h-1)*.005,len(bias))
        y = (rows[:,2,None]+bias).ravel()
        data.append((early,joint,y))
    z = np.arange(-48,49)/8
    mass = np.exp(-z*z/2)
    mass /= mass.sum()
    tx = np.arange(-8000,8001)/1000
    table = np.array([erfc(-x/sqrt(2))/2 for x in tx])
    @lru_cache(None)
    def merit(point):
        ei,ai,mi,bi,k1,k2 = point
        if not (35<=ei<=80 and 0<=bi<mi<ai<=300 and 1900<=k1<=k2<=3600):
            return -1.,0
        e,a,m,b = np.array(point[:4])/1000
        u,v = k1/100000,k2/100000
        def shape(y):
            return a*y-(a-m)*np.maximum(y-u,0)-(m-b)*np.maximum(y-v,0)
        edges = []
        for h,(early,joint,y) in enumerate(data):
            sign = 2*h-1
            center = joint-e*early+shape(y)
            # Candidate generation only. Distant grid points re-enter the global proof.
            ix = np.argsort(-sign*center)[:120]
            early,joint,y = early[ix,None],joint[ix,None],y[ix,None]
            delta = np.sqrt((1-y*y)/NL)*z
            score = joint-e*early+.0263*delta+shape(y+delta)
            sd = np.sqrt(1/NL+e*e*(1-early*early)/NE)
            cut = center[ix,None]+sign*1.645*sd
            for _ in range(2):
                risk = np.interp(sign*(score-cut)/sd,tx,table)@mass
                cut += sign*(risk[:,None]-.05)*sd/.103
            edges.append(cut.max() if h else cut.min())
        return float(edges[0]-edges[1]),round(sum(edges)*10**12/2)
    best = []
    for point in [(59,125,46,17,2535,2769),(58,147,65,4,2480,2707),
                  (59,104,55,6,2630,2630),(54,160,72,4,2470,2700)]:
        for steps in [(2,8,5,3,30,30),(1,4,3,2,12,12),(1,2,2,1,4,4),(1,1,1,1,1,1)]:
            while True:
                choices = [point]
                for j,step in enumerate(steps):
                    for sign in (-1,1):
                        other = list(point)
                        other[j]+=sign*step
                        choices.append(tuple(other))
                new = max(choices,key=merit)
                if new==point:
                    break
                point = new
        best.append((merit(point),point))
    return max(best)


if __name__=='__main__':
    print(screen(.00885))
    print(conditional_screen(.00885))
