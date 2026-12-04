"""Grid design of two affine gates with independently selectable early and late weights."""
from functools import lru_cache
from math import erfc,sqrt

import numpy as np

from long_leaf_oracle import nominal
from long_leaf_score import DELTA,ROUTE


@lru_cache(None)
def grid():
    # Refine the diagonal separately because the closest negative laws lie there.
    pts = sorted({(float(DELTA)*i/14,float(DELTA)*j/14) for i in range(15) for j in range(i+1)}
                 |{(float(x),float(x)) for x in np.linspace(.65,float(DELTA),211)})
    return np.array([[nominal(p,h)[:3] for p in pts] for h in (0,1)])


def support(e,a,rho):
    return .005*(1+abs(e-a))+rho*max(0,min(e,a))


def pilot(rho, target=1.652, fixed=False):
    pos,neg = grid()
    f = float(ROUTE)
    q = 1-f
    @lru_cache(None)
    def plane(ei,ai):
        e,a = ei/1000,ai/1000
        bias = support(e,a,rho)
        sd = sqrt(e*e/f+(1+a*a+2*abs(a)*.027)/q)
        score = np.array([-e,1,a])
        return (pos@score).min()-bias,(neg@score)+bias,sd
    best = []
    for ei in range(40,77,4):
        for ai in range(40,141,8):
            p1,n1,s1 = plane(ei,ai)
            for ej in ([ei] if fixed else range(20,85,4)):
                for aj in range(-12,37,4):
                    p2,n2,s2 = plane(ej,aj)
                    pm,_,_ = plane((ei+ej)/2,(ai+aj)/2)
                    # Exact risk uses a variance bound for the contrast and a checked tail.
                    sd_d = sqrt(((ei-ej)/1000)**2/f+((ai-aj)/1000)**2/q)
                    band = 3.0*sd_d/1000
                    s = max(s1,s2)
                    c1,c2 = p1-target*s/1000,p2-target*s/1000
                    excess = max(0,c1+c2-2*(pm-target*s/1000)+band)
                    for fraction in (0,.25,.5,.75,1):
                        x,y = c1-fraction*excess,c2-(1-fraction)*excess
                        zn = np.maximum((x-n1)/s1,(y-n2)/s2).min()*1000
                        item = (float(zn),ei,ai,ej,aj,round(x*1e12),round(y*1e12),round(band*1e12))
                        if not best or item>best[0]:
                            best=[item]
    return best[0]


def conditional_design(rho, starts=None):
    pos,neg = grid()
    f = float(ROUTE)
    q = 1-f
    vertices = np.unique(np.r_[np.linspace(-.005,.005,15),-.005+rho,.005-rho])
    normal_x = np.linspace(-8,8,1601)
    normal_cdf = np.array([erfc(-x/sqrt(2))/2 for x in normal_x])
    points = []
    for h,fields in enumerate((pos,neg)):
        E,J,A = fields.T
        a = (A[:,None]+vertices).ravel()
        e = (E[:,None]+(np.maximum(-.005,vertices-rho) if h else
                       np.minimum(.005,vertices+rho))).ravel()
        j = np.repeat(J+(.005 if h else -.005),len(vertices))
        points.append((e,j,a,np.sqrt((1-a*a)/(q*1e6))))
    @lru_cache(None)
    def evaluate(ei,ai,bi,ki):
        e,a,b,k = ei/1000,ai/1000,bi/1000,ki/100000
        if not (.015<=e<=.12 and 0<=b<=a<=.32 and .016<=k<=.050):
            return (-1.,0)
        boundary = []
        for h,(E,J,A,sd) in enumerate(points):
            z = (A-k)/sd
            frac = np.interp(z,normal_x,normal_cdf)
            hinge = (A-k)*frac+sd*np.exp(-z*z/2)/sqrt(2*np.pi)
            slope = a-(a-b)*frac
            variance = (1+slope*slope+2*.021*slope)/q+e*e*(1-E*E)/f
            mean = J-e*E+a*A-(a-b)*hinge
            cutoff = mean+(1 if h else -1)*1.652*np.sqrt(variance)/1000
            boundary.append(cutoff.max() if h else cutoff.min())
        return float(boundary[0]-boundary[1]),round(sum(boundary)*UNIT_LOCAL/2)
    UNIT_LOCAL=10**12
    results = []
    for point in starts or [(56,56,4,3034),(55,95,12,2650),(50,140,9,2530),(62,73,0,2800)]:
        for delta in [(4,12,4,100),(2,5,2,30),(1,2,1,10),(1,1,1,3)]:
            while True:
                values = [(evaluate(*point),point)]
                for j,step in enumerate(delta):
                    for sign in (-1,1):
                        other = list(point)
                        other[j]+=sign*step
                        values.append((evaluate(*other),tuple(other)))
                val,new = max(values)
                if new==point:
                    break
                point=new
        results.append((evaluate(*point),point))
    return max(results)


if __name__=='__main__':
    for r in (.00855,.00865,.0088):
        print(r,conditional_design(r),flush=True)
