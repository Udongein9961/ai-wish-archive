"""Probe interval coverage, compare against native full spectra, and force a level crossing."""
import json
from certificate import BUDGET,cap,interval,witness
from operators import HERE,blocks,case,matrix,np
from common import full
from response import Coverage,assignment


def crossing():
    # Endpoint gaps are 0.2. At the midpoint a genuine avoided crossing appears.
    def point(t):
        return tuple(np.array([[v]]) for v in (t,-t,1e-6))
    ends=[point(-.1),point(.1)]
    xs=[witness(*pt)[0] for pt in ends]
    bounds=[cap(*pt,x) for pt,x in zip(ends,xs,strict=True)]
    joint=interval(*ends,*xs)
    at_zero=float(abs(np.linalg.eigvalsh([[0,1e-6],[1e-6,0]])).max())
    assert max(bounds)<BUDGET<at_zero<=joint
    return dict(endpoints=bounds,intervalBound=joint,midpointDisplacement=at_zero)


def main():
    p=case('N2')
    with np.load(HERE/'quadrupole.npz') as z:
        v,offset=z['v'],z['e'].item()
    h0=matrix(p,p['h'],p['g'])
    h1=matrix(p,v,np.zeros_like(p['g']))
    mask=assignment(p,'auto')
    known=assignment(p,'inversion')
    assert np.array_equal(mask,known) or np.array_equal(mask,~known)
    rows=[]
    for width in (1e-5,1e-4,1e-3,1e-2):
        cover=Coverage(h0,h1,mask,width)
        samples=[]
        for t in np.linspace(-width,width,65):
            a,c,b=blocks(h0+t*h1,mask)
            naive=np.sort(np.r_[np.linalg.eigvalsh(a),np.linalg.eigvalsh(c)])
            ref=full(p['h']+t*v,p['g'],0.,p['a'],p['b'])
            err=float(max(abs(naive-ref)))
            passed=cover.allowed(t)
            if passed:
                assert err<BUDGET
            samples.append(dict(t=float(t),discardError=err,passCertificate=passed))
        span=sum(hi-lo for lo,hi,bnd in cover.leaves if bnd<=BUDGET)
        rows.append(dict(width=width,leaves=cover.leaves,witnessCount=cover.count,
                         certifiedFraction=span/(2*width),samples=samples))
        print(width,len(cover.leaves),cover.count,span/(2*width),
              max(x['discardError'] for x in samples),sum(x['passCertificate'] for x in samples))
    (HERE/'field-check.json').write_text(json.dumps(dict(intervals=rows,control=crossing()),indent=1)+'\n')


if __name__=='__main__':
    main()
