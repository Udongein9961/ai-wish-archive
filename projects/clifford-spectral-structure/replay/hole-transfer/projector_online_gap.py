"""Diagnose the rejected 0.8 Angstrom N2 rank-one target using independent assemblies."""
import json
from fractions import Fraction
import numpy as np
from pyscf import fci
from scipy.linalg.lapack import dsyevx
from projector_bench import HERE
from projector_online_probe import cohort
from projector_origin_bench import Lapack
from projector_response import SPAN,assemble


def projector(u,k):
    return u[:,:k]@u[:,:k].T


def negative_count(h,shift):
    """Exact Jacobi signature via consecutive Bareiss leading minors, without pivoting."""
    n=len(h)
    m=[[Fraction(x)-(shift if i==j else 0) for j,x in enumerate(row)] for i,row in enumerate(h)]
    denominator=max(x.denominator for row in m for x in row)
    # All numbers are dyadic. A common positive scale preserves inertia.
    a=[[x.numerator*(denominator//x.denominator) for x in row] for row in m]
    previous=1
    negative=0
    for k in range(n):
        pivot=a[k][k]
        if pivot==0:
            return None
        negative+=int((pivot<0)!=(previous<0))
        for i in range(k+1,n):
            for j in range(i,n):
                value,remainder=divmod(a[i][j]*pivot-a[i][k]*a[k][j],previous)
                assert remainder==0
                a[i][j]=a[j][i]=value
        previous=pivot
    return negative


def enclosing_ranks(h,v):
    assert np.array_equal(h,h.T) and np.array_equal(v,v.T)
    d=np.linalg.eigvalsh(h)
    rows=[[Fraction(x) for x in row] for row in v]
    radii=[sum(abs(x) for j,x in enumerate(row) if j!=i) for i,row in enumerate(rows)]
    slope_width=max(row[i]+radii[i] for i,row in enumerate(rows))-min(row[i]-radii[i] for i,row in enumerate(rows))
    shrink=Fraction(SPAN)*slope_width
    result={}
    for requested in (1,5):
        for k in range(requested,len(h)):
            gap=d[k]-d[k-1]
            lo,hi=map(Fraction,(d[k-1]+.1*gap,d[k]-.1*gap))
            floor=hi-lo-shrink
            if floor>0 and negative_count(h,lo)==negative_count(h,hi)==k:
                result[requested]=dict(rank=k,uniformGapLower=str(floor),centerBracket=[str(lo),str(hi)])
                break
    return result


def main():
    cohort_result=json.loads((HERE/'projector-online-probe.json').read_bytes())
    stairs=json.loads((HERE/'projector-online-steps.json').read_bytes())
    for case in [*cohort_result['cases'].values(),*stairs.values()]:
        for method,rounded in case['ms'].items():
            clocks=np.array([r['ns'][method] for r in case['runs']])
            assert np.all(np.diff(clocks,axis=1)>0) and np.array_equal(np.median(clocks,axis=0)*1e-6,rounded)
        if case.get('accepted'):
            assert max(map(Fraction,case['exact']))<Fraction(1,10**6) and max(case['peak'])<1e-6
    rejected_targets=[n for n,c in cohort_result['cases'].items() if max(c['peak'])>=1e-6]
    name,p,o,_=next(row for row in cohort() if row[0].endswith('asf_r0p8000'))
    assert rejected_targets==[name] and not cohort_result['cases'][name]['accepted']
    h,v=assemble(p)
    merged=enclosing_ranks(h,v)
    assert len(merged)==2 and merged[1]['rank']<merged[5]['rank']
    ranks=sorted({1,2,5,*[v['rank'] for v in merged.values()]})
    direct=Lapack(h,v,o,dsyevx)
    ts=np.random.default_rng(138955).uniform(-SPAN,SPAN,2048)
    probes=np.r_[[-SPAN,SPAN,0.],ts[::64]]
    rows=[]
    for t in probes:
        a=h+t*v
        # Reproduce the same addition and rounding order as the numerical benchmark.
        _,b=fci.direct_spin1.pspace(p['h']+t*p['h'],p['g'],6,(5,1),np=36)
        d,u=np.linalg.eigh(a)
        e,w=np.linalg.eigh(b)
        # Constant energy offsets have no effect on eigenspaces.
        delta=a-b
        delta-=np.eye(len(a))*np.mean(np.diag(delta))
        eps=1e-12*np.linalg.norm(a,2)
        tilt=eps*(np.outer(u[:,0],u[:,0])-np.outer(u[:,1],u[:,1]))
        plus,minus=[np.linalg.eigh(a+sign*tilt)[1] for sign in (1,-1)]
        rows.append(dict(t=t,gaps=(d[1:6]-d[:5]).tolist(),refGaps=(e[1:6]-e[:5]).tolist(),
                         centeredAssemblyDistance=float(np.linalg.norm(delta,2)),
                         residual=float(np.linalg.norm(a@u-u*d,2)),
                         directError=float(np.linalg.norm(direct.values(t)[0]-projector(w,1),2)),
                         projectors={k:float(np.linalg.norm(projector(u,k)-projector(w,k),2)) for k in ranks},
                         relativePerturbation=eps/np.linalg.norm(a,2),
                         perturbedProjectors={k:float(np.linalg.norm(projector(plus,k)-projector(minus,k),2))
                                              for k in ranks}))
    for proof in merged.values():
        k=proof['rank']
        assert max(max(r['projectors'][k],r['perturbedProjectors'][k]) for r in rows)<1e-6
    record=dict(operator=name,enclosing=merged,probes=rows)
    (HERE/'projector-online-gap.json').write_text(json.dumps(record,indent=2,allow_nan=False)+'\n')
    print('gap range',min(r['gaps'][0] for r in rows),max(r['gaps'][0] for r in rows),
          'max direct P1',max(r['directError'] for r in rows),flush=True)


if __name__=='__main__':
    main()
