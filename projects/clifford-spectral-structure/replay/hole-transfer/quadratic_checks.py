"""Independent dyadic replay and adversarial crossing controls for quadratic pencils."""
from fractions import Fraction as F
import json
from quadratic_curve import QuadraticCurve, SubspaceCurve, SubspaceLinear, np
from curve_checks import (HERE, WIDTH, columns, combine, dyadic, followup_inputs,sqrt_upper,
                          product, scale, subtract, trans, upper)
from cohort import ROOT,cases
from spectral_curve import SpectralCurve
from study import full


def add(a,b):
    return combine(a,b,1)


def coefficients(y):
    left,center,right=y
    return (scale(subtract(right,left),F(1,2)),
            scale(add(subtract(left,center),subtract(right,center)),F(1,2)))


def spectral_cap(m):
    # Singular vectors only propose a basis. All norm estimates below are rational.
    z,k=m
    approx=np.ldexp(z.astype(float),-k)
    basis=dyadic(np.linalg.svd(approx,full_matrices=False)[2].T)
    orth=upper(subtract(product(trans(basis),basis),dyadic(np.eye(z.shape[1]))))
    assert orth<1
    mw=product(m,basis)
    gram=product(trans(mw),mw)
    return sqrt_upper(F(int(abs(gram[0]).sum(axis=1).max()),1<<gram[1])/(1-orth))


def audit(curve):
    h,v,identity=map(dyadic,(curve.h,curve.v,np.eye(len(curve.h))))
    lo=-F(curve.width)
    records=[]
    for end,seg in zip(curve.ends,curve.segments,strict=True):
        hi=F(end)
        assert hi>lo
        record=dict(lo=float(lo),hi=end)
        if seg is None:
            record['direct']=True
        else:
            assert (F(seg.lo),F(seg.hi))==(lo,hi)
            ds=list(map(dyadic,seg.values))
            qs=list(map(dyadic,seg.vectors))
            norms=[]
            for t,d,q in zip((lo,(lo+hi)/2,hi),ds,qs,strict=True):
                residual=subtract(product(add(h,scale(v,t)),q),columns(q,d))
                norms.append(upper(residual))
            q1,q2=coefficients(qs)
            d1,d2=coefficients(ds)
            cubic=subtract(scale(product(v,q2),(hi-lo)/2),add(columns(q1,d2),columns(q2,d1)))
            quartic=columns(q2,d2)
            orth=upper(subtract(product(trans(qs[1]),qs[1]),identity))
            floor=1-orth-upper(q1)-upper(q2)
            assert floor>0
            num=F(5,4)*max(norms)+F(2,5)*upper(cubic)+upper(quartic)/4
            if seg.correction is not None:
                y=dyadic(seg.correction)
                hmid=add(h,scale(v,(hi+lo)/2))
                c=add(cubic,subtract(product(hmid,y),columns(y,ds[1])))
                b4=subtract(subtract(scale(product(v,y),(hi-lo)/2),quartic),columns(y,d1))
                b5=columns(y,d2)
                floor-=F(385,1000)*upper(y)
                assert floor>0
                num=(F(5,4)*max(norms)+F(385,1000)*spectral_cap(c)+spectral_cap(b4)/4+
                     F(385,1000)*spectral_cap(b5))
            magnitude=F(float(max(abs(d).max() for d in seg.values)))
            rounding=(magnitude+abs(F(curve.e))+1)*F(1,2**47)
            cap=num/floor+rounding
            assert cap<F(1,10**9)
            record.update(upper=float(cap),rationalUpper=str(cap))
        records.append(record)
        lo=hi
    assert lo==F(curve.width)
    return records


def coverage(curve):
    left=-curve.width
    lengths=[]
    for right,seg in zip(curve.ends,curve.segments,strict=True):
        if seg is not None:
            lengths.append(right-left)
        left=right
    return dict(leaves=len(curve.ends),fallback=sum(s is None for s in curve.segments),
                fraction=sum(lengths)/(2*curve.width),
                nodes=curve.nodes if hasattr(curve,'nodes') else len(curve.ends)+1)


def controls():
    out=[]
    for coupling in (0.,3e-8):
        curve=object.__new__(QuadraticCurve)
        curve.h=np.array([[0.,coupling],[coupling,0.]])
        curve.v=np.diag([1.,-1.])
        curve.e=0.
        curve.construct(10*WIDTH)
        ts=np.linspace(-curve.width,curve.width,2049)
        err=max(float(abs(curve.values(t,0)-np.linalg.eigvalsh(curve.h+t*curve.v)).max()) for t in ts)
        assert err<1e-9
        out.append(dict(coupling=coupling,maxError=err,coverage=coverage(curve),proof=audit(curve)))
    return out


def main():
    results={}
    for name,p in [(row['id'],p) for row,_,p in cases()]+[
                    (name,p) for name,p in followup_inputs() if name.startswith('fes_')]:
        rows=[]
        for factor in ((10,100) if name.startswith(('fe2s2_','u2_','fes_')) else (10,)):
            width=WIDTH*factor
            quad=QuadraticCurve(p,width)
            linear=SpectralCurve(p,width)
            grid=np.linspace(-width,width,129)
            aligned=SubspaceCurve(p,width)
            aligned_linear=SubspaceLinear(p,width)
            reference=[full(p['h']+t*p['h'],p['g'],p['e'],p['a'],p['b']) for t in grid]
            def error(curve):
                return max(float(abs(curve.values(t,p['e'])-ref).max()) for t,ref in zip(grid,reference,strict=True))
            err,aligned_error=error(quad),error(aligned)
            assert max(err,aligned_error,error(aligned_linear))<1e-9
            rows.append(dict(width=width,linear=coverage(linear),quad=coverage(quad),
                             maxError=err,proof=audit(quad),aligned=coverage(aligned),
                             alignedLinear=coverage(aligned_linear),alignedMaxError=aligned_error,
                             alignedProof=audit(aligned)))
        results[name]=rows
    (HERE/'quadratic-checks.json').write_text(json.dumps(dict(cases=results,controls=controls(),field=field_checks()),
                                                       indent=2,allow_nan=False)+'\n')


def field_inputs():
    from scan_geometries import points,quadrupole
    catalog=json.loads((ROOT/'two-hole-study/catalog.json').read_bytes())
    hashes={r['id']:r['integral_sha256'] for r in catalog['datasets']}
    for original in points()['N2']:
        p=dict(original,a=5,b=1)
        field,digest=quadrupole(p,hashes)
        yield p,field,digest


def field_checks():
    results=[]
    for p,field,digest in field_inputs():
        width=10*WIDTH
        bank=SubspaceCurve(p,width,direction=field)
        plain=QuadraticCurve(p,width,direction=field)
        linear=SubspaceLinear(p,width,direction=field)
        error=max(float(abs(bank.values(t,p['e'])-full(p['h']+t*field,p['g'],p['e'],5,1)).max())
                  for t in np.linspace(-width,width,129))
        assert error<1e-9
        results.append(dict(distance=p['r'],hash=digest,maxError=error,aligned=coverage(bank),
                            plain=coverage(plain),alignedLinear=coverage(linear),proof=audit(bank)))
    return results


if __name__=='__main__':
    main()
