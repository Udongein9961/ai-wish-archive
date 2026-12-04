"""Compare spectrum displacement to coupling bounds on the frozen and the fresh candidates."""
import json
from certificate import BUDGET, cap, norms, witness
from operators import FILES, HERE, blocks, case, matrix, np, propose


def evaluate():
    rows = []
    for name in FILES:
        p = case(name)
        for mode in ('replay','fitted','aligned','raw'):
            h,g,_,ix,mask = propose(p,mode)
            a,c,b = blocks(matrix(p,h,g),ix)
            x,energies,report = witness(a,c,b)
            report.update(molecule=name, proposal=mode, mask=mask, bound=cap(a,c,b,x),
                          firstOrderBound=norms(b)[0], observed=float(max(abs(energies+p['e']-p['ref']))))
            assert report['observed'] < report['bound'] + 2e-12
            rows.append(report)
    return rows


def controls():
    # Equal diagonal energies and a genuine resonant coupling; detuned and exactly decoupled variants.
    trials = []
    for gap,coupling in [(0.,2e-8),(1e-3,2e-8),(0.,0.)]:
        a,c,b = [np.array([[z]]) for z in (0.,gap,coupling)]
        x,energies,_ = witness(a,c,b)
        bound = cap(a,c,b,x)
        error = float(max(abs(np.linalg.eigvalsh([[0,coupling],[coupling,gap]])-energies)))
        assert error <= bound+1e-18 and (bound<=BUDGET)==(gap>0 or coupling==0)
        trials.append(dict(gap=gap,coupling=coupling,bound=bound,error=error))
    return trials


if __name__=='__main__':
    results = dict(molecules=evaluate(),controls=controls())
    (HERE/'static.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    for r in results['molecules']:
        print(r['molecule'],r['proposal'],r['mask'],r['firstOrderBound'],r['bound'],r['observed'])
