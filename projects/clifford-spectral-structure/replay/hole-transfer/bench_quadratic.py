"""Node-matched and full-coverage baselines at ten times the previous width."""
import json
import platform
from random import Random
import scipy
import pyscf
from quadratic_checks import audit,coverage,followup_inputs
from quadratic_curve import QuadraticCurve,SubspaceCurve,SubspaceLinear
from spectral_curve import SpectralCurve,WIDTH
from bench_transfer import grid,write_trials
from dispatch_timing import timed,summary
from cohort import AffineHole,HERE,cases,np


class FineLinear(SpectralCurve):
    max_depth=10


def audited(p,width,cls):
    curve=cls(p,width)
    audit(curve)
    return curve


def main():
    rng=Random(215137)
    width=10*WIDTH
    points=grid()*10
    results={}
    trials={}
    inputs=[(n,p) for n,p in followup_inputs() if n.startswith(('u2_','fe2s2_','fes_'))]
    for row,_,p in cases():
        if row['id'] in ('molvqe21_n2_equi_cc_pvtz_0','n2_ccpvdz_cas6e6o_fixed_size_asf_r1p0000'):
            inputs.append((row['id'],p))
    for name,p in inputs:
        methods=dict(selected=lambda:QuadraticCurve(p,width),linear65=lambda:SpectralCurve(p,width),
                     hole=lambda:AffineHole(p),subspace=lambda:SubspaceCurve(p,width),
                     subspaceLinear=lambda:SubspaceLinear(p,width))
        if 'n2_' in name:
            methods['auditedSubspace']=lambda:audited(p,width,SubspaceCurve)
        else:
            methods.update(fineLinear=lambda:FineLinear(p,width),audited=lambda:audited(p,width,QuadraticCurve))
        rows=timed(methods,p,p['h'],0.,points,7,rng)
        stats=summary([rows],[1,33,129,513,2049])
        stats['prep']={m:float(np.median([r['prep'] for r in rows['trials'] if r['mode']==m])) for m in methods}
        stats['coverage']={k:coverage(methods[k]()) for k in ('selected','subspace','linear65','subspaceLinear','fineLinear')
                           if k in methods}
        results[name]=stats
        trials[name]=rows
        print(name,stats['prep'],flush=True)
    write_trials(HERE/'quadratic-times.json.gz',dict(grid=points.tolist(),cases=trials))
    (HERE/'quadratic-costs.json').write_text(json.dumps(dict(cases=results,runtime=[
        platform.processor(),platform.python_version(),np.__version__,scipy.__version__,pyscf.__version__,
        pyscf.lib.num_threads()]),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
