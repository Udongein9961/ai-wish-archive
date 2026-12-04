"""Test the rejected interpolation candidate against direct spectra at interior points."""
import json
import math
from quadratic_checks import HERE,WIDTH,field_inputs,followup_inputs
from quadratic_curve import SubspaceCurve,coefficients,np
from study import full


def probe(p,direction,width):
    curve=SubspaceCurve(p,width,direction=direction)
    records=[]
    lo=-width
    for hi,segment in zip(curve.ends,curve.segments,strict=True):
        if segment is None:
            def node(t):
                d,q=np.linalg.eigh(curve.h+t*curve.v)
                return d,q,0.,0.
            mid=(hi+lo)*.5
            d,q,_,_=node(mid)
            a=curve.align_node(q,node(lo),lo)[0]
            b=curve.align_node(q,node(hi),hi)[0]
            d1,d2=coefficients(a,d,b)
            errors=[]
            for x in np.cos(np.pi*np.arange(1,32)/32):
                t=mid+(hi-lo)*.5*x
                values=np.sort(d+x*(d1+x*d2))+p['e']
                ref=full(p['h']+t*direction,p['g'],p['e'],p['a'],p['b'])
                errors.append((float(abs(values-ref).max()),float(t)))
            error,t=max(errors)
            records.append(dict(lo=lo,hi=hi,observed=error,t=t))
        lo=hi
    return records


def residual_control():
    # Rotating an only approximately degenerate eigenbasis changes its node residual.
    curve=object.__new__(SubspaceCurve)
    curve.h=np.diag([0.,7e-12])
    curve.v=np.zeros((2,2))
    c,s=math.cos(.4),math.sin(.4)
    reference=np.array([[c,-s],[s,c]])
    d,q,res,_=curve.align_node(reference,(curve.h.diagonal(),np.eye(2),0.,0.),0.)
    actual=float(np.linalg.norm(curve.h@q-q*d))
    assert np.linalg.norm(q-reference)<1e-14 and actual==res and res>1e-12
    return dict(before=0.,after=actual)


if __name__=='__main__':
    field={str(p['r']):probe(p,v,10*WIDTH) for p,v,_ in field_inputs()}
    scaling={name:probe(p,p['h'],100*WIDTH) for name,p in followup_inputs()
             if name.startswith(('fe2s2_','u2_','fes_'))}
    (HERE/'quadratic-failures.json').write_text(json.dumps(dict(field=field,scaling100=scaling,
                    rotation=residual_control()),indent=2,allow_nan=False)+'\n')
