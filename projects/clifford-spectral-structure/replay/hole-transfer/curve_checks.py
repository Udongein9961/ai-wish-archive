"""Replay the interpolation certificate using exact integer dot products."""
from fractions import Fraction as F
from math import isqrt
import json
from spectral_curve import SpectralCurve,WIDTH,np
from cohort import HERE,cases
from integer_audit import dyadic,product,combine,trans,upper
from dispatch_checks import transfer_cases


def scale(pair,t):
    t=F(t)
    assert t.denominator & (t.denominator-1)==0
    return pair[0]*t.numerator,pair[1]+t.denominator.bit_length()-1


def subtract(a,b):
    return combine(a,b,-1)


def columns(a,d):
    return a[0]*d[0],a[1]+d[1]


def sqrt_upper(x):
    return F(isqrt((x.numerator<<240)//x.denominator)+1,1<<120)


def exact(curve):
    h,v=dyadic(curve.h),dyadic(curve.v)
    identity=dyadic(np.eye(len(curve.h)))
    checks=[]
    left=-curve.width
    for right,seg in zip(curve.ends,curve.segments,strict=True):
        record=dict(lo=left,hi=right)
        if seg is None:
            record['direct']=True
        else:
            assert (left,right)==(seg.lo,seg.hi)
            q,u=dyadic(seg.q),dyadic(seg.u)
            a,b=dyadic(seg.left),dyadic(seg.right)
            errors=[]
            orth=[]
            for t,w,d in ((left,q,a),(right,u,b)):
                m=combine(h,scale(v,t),1)
                errors.append(upper(subtract(product(m,w),columns(w,d))))
                orth.append(upper(subtract(product(trans(w),w),identity)))
            change=subtract(u,q)
            mixed=subtract(scale(product(v,change),F(right)-F(left)),columns(change,subtract(b,a)))
            floor_squared=1-max(orth)-upper(change)**2/4
            assert floor_squared>0
            cap=sqrt_upper((max(errors)+upper(mixed)/4)**2/floor_squared)
            # Covers normalized position, linear evaluation, sorting and the final scalar shift.
            magnitude=max(map(lambda x:abs(F(x)),[*seg.left,*seg.right]))
            rounding=(magnitude+abs(F(curve.e))+1)*F(1,2**49)
            assert cap+rounding<F(1,10**9)
            record.update(upper=float(cap+rounding),rationalUpper=str(cap+rounding))
        checks.append(record)
        left=right
    assert left==curve.width
    return checks


def followup_inputs():
    decisions=json.loads((HERE/'masks.json').read_bytes())
    for row,cohort,p in cases():
        if cohort=='native' or len(decisions[row['id']]['sizes'])==1:
            yield row['id'],p
    for name,p in transfer_cases():
        if name=='fes_anorccmb_cas6e6o_r1p8260':
            yield name,p


def controls():
    out=[]
    for coupling in (0.,3e-8):
        curve=object.__new__(SpectralCurve)
        curve.h=np.array([[0.,coupling],[coupling,0.]])
        curve.v=np.diag([1.,-1.])
        curve.e=0.
        curve.construct(WIDTH)
        naive=np.linalg.eigvalsh(curve.h-WIDTH*curve.v)*.5+np.linalg.eigvalsh(curve.h+WIDTH*curve.v)*.5
        grid=np.linspace(-WIDTH,WIDTH,1025)
        error=max(abs(curve.values(t,0)-np.linalg.eigvalsh(curve.h+t*curve.v)).max() for t in grid)
        assert error<1e-9
        out.append(dict(coupling=coupling,naiveCenterError=float(abs(naive-np.linalg.eigvalsh(curve.h)).max()),
                        maxError=float(error),intervals=exact(curve)))
    return out


if __name__=='__main__':
    result={name:exact(SpectralCurve(p)) for name,p in followup_inputs()}
    (HERE/'curve-audit.json').write_text(json.dumps(dict(cases=result,controls=controls()),indent=2)+'\n')
