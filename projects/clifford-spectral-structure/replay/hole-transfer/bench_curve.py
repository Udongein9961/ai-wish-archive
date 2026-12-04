"""Price the spectral continuation on the three rejected archives and three controls."""
from math import hypot
from random import Random
import json
from bench_transfer import grid,write_trials
from cohort import HERE, np, AffineHole, MomentSearch, Solver
from curve_checks import exact, followup_inputs
from spectral_curve import SpectralCurve,WIDTH
from dispatch_timing import timed,summary


class TwoPairs:
    """Closed form for both 2x2 symmetric pencils after the same verified cut."""
    def __init__(self,p):
        self.lines=[]
        for a,b in MomentSearch(p).parts:
            assert a.shape==b.shape==(2,2)
            self.lines.append(tuple(float(v) for m in (a,b) for v in
                                    ((m[0,0]+m[1,1])/2,(m[0,0]-m[1,1])/2,m[0,1])))

    def values(self,t,e):
        if not -WIDTH<=t<=WIDTH:
            raise ValueError('outside the verified interval')
        roots=[]
        for c,d,f,cv,dv,fv in self.lines:
            radius=hypot(d+t*dv,f+t*fv)
            center=(c+t*cv)+e
            roots.extend((center-radius,center+radius))
        return np.array(sorted(roots))


def audited(p):
    curve=SpectralCurve(p)
    exact(curve)
    return curve


if __name__=='__main__':
    costs={}
    trials={}
    points=grid()
    rng=Random(42971)
    for name,p in followup_inputs():
        factories=dict(selected=lambda:SpectralCurve(p),checkedCurve=lambda:audited(p),
                       cut=lambda:MomentSearch(p),hole=lambda:AffineHole(p),support=lambda:Solver(p,'all-parities'))
        if len(p['h'])==2:
            factories['closedPairs']=lambda:TwoPairs(p)
        rows=timed(factories,p,p['h'],0.,points,7,rng)
        costs[name]=summary([rows],[1,33,513,1109,2049])
        trials[name]=rows
        print(name,flush=True)
    write_trials(HERE/'curve-times.json.gz',dict(grid=points.tolist(),cases=trials))
    (HERE/'curve-costs.json').write_text(json.dumps(costs,indent=2)+'\n')
