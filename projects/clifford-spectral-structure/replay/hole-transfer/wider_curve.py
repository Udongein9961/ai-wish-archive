"""Stress the fixed segment budget while increasing the span of the same perturbation."""
import json
from curve_checks import HERE,exact,followup_inputs
from spectral_curve import SpectralCurve,WIDTH,np
from study import full


if __name__=='__main__':
    results={}
    for name,p in followup_inputs():
        if not name.startswith(('fe2s2_','u2_')):
            continue
        rows=[]
        for factor in (1,10,100):
            width=factor*WIDTH
            curve=SpectralCurve(p,width)
            segments=exact(curve)
            fraction=sum((s['hi']-s['lo']) for s in segments if 'upper' in s)/(2*width)
            peak=max(float(abs(curve.values(t,p['e'])-
                               full(p['h']+t*p['h'],p['g'],p['e'],p['a'],p['b'])).max())
                     for t in np.linspace(-width,width,257))
            assert peak<1e-9
            rows.append(dict(width=width,interpolatedFraction=fraction,count=len(segments),
                             fallback=sum('direct' in s for s in segments),maxError=peak))
        results[name]=rows
    (HERE/'widths.json').write_text(json.dumps(results,indent=2)+'\n')
