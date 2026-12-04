"""Second residual correction for a candidate parity split; audit and profile it separately."""
import json
import sys
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'threshold-study'))
from study import (BUDGET, WIDTH, Solver, TotalSpin, block_diag, cases, cistring,
                   matrix, np, propose, sector_coverage, vstack)
from bounds import inspect_interval
from witness import make

TARGET = 'molvqe21_m_benzyne_equi_cc_pvtz_2'


def first_step(sector, t, soft):
    eigensystems = [np.linalg.eigh(h + t*v) for h, v in sector.parts]
    energy = np.concatenate([values for values, _ in eigensystems])
    basis = block_diag(*(vectors for _, vectors in eigensystems))
    leak = (sector.h - sector.d) + t*(sector.slope - sector.ds)
    v = basis.T @ leak @ basis
    gap = energy[None, :] - energy[:, None]
    inverse = gap / (gap**2 + soft**2)
    x = inverse * v
    remainder = v - gap*x + v@x
    return basis, gap, inverse, x, remainder


def finish_step(step, entries=None):
    basis, _, inverse, x, remainder = step
    if entries is not None:
        weights = abs(remainder)
        np.fill_diagonal(weights, 0)
        selected = np.argsort(-weights.ravel(), kind='stable')[:entries]
        keep = np.zeros(remainder.size, dtype=bool)
        keep[selected] = True
        remainder = remainder * keep.reshape(remainder.shape)
    x = x + inverse * remainder
    return np.eye(len(x)) + basis@x@basis.T, dict(groups=[])


def corrected(sector, t, *, soft, entries=None, **_):
    return finish_step(first_step(sector,t,soft), entries)


def verify_sector(sector, width, limit, **kwargs):
    return sector_coverage(sector, width, limit, witness=corrected, **kwargs)


def save(name, data):
    (HERE/name).write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')


def diagnose(sector):
    values, vectors = zip(*(np.linalg.eigh(h) for h, _ in sector.parts))
    basis = block_diag(*vectors)
    q, _ = make(sector, 0., soft=5e-6, amplitude=1e-10)
    defect = basis.T @ (sector.h@q - q@sector.d) @ basis
    energy = np.concatenate(values)
    top = []
    for index in np.argsort(-abs(defect).ravel(), kind='stable')[:12]:
        i, j = np.unravel_index(index, defect.shape)
        top.append(dict(i=int(i), j=int(j), sameParity=bool(sector.labels[i]==sector.labels[j]),
                        gap=float(energy[j]-energy[i]), residual=float(defect[i,j])))
    ablation = []
    for entries in (0, 2, 16, 256, 4096, None):
        center, _ = corrected(sector, 0., soft=5e-6, entries=entries)
        ends = [corrected(sector,t,soft=5e-6,entries=entries)[0] for t in (-WIDTH,WIDTH)]
        ablation.append(dict(entries=entries, center=inspect_interval(sector,0,0,[center]*2)['bound'],
                             wholeChord=inspect_interval(sector,-WIDTH,WIDTH,ends)['bound']))
    return dict(oldNorm=float(np.linalg.norm(defect, 2)), oldLargest=top, ablation=ablation)


def proof(p):
    arrays = {}
    rows = []
    def capture(sector, width, limit, **kwargs):
        row, nodes = verify_sector(sector, width, limit, **kwargs)
        prefix = f's{len(rows)}_'
        assert row['route'] != 'rejected'
        for key in ('h','slope','d','ds'):
            arrays[prefix+key] = getattr(sector, key)
        times = sorted(nodes)
        for j,t in enumerate(times):
            arrays[prefix+'q'+str(j)] = nodes[t]
        rows.append(dict(**row,times=times, sizes=[len(h) for h,v in sector.parts]))
        if len(sector.h)==189:
            save('diagnosis.json', diagnose(sector))
        return row,nodes

    solver = Solver(p,'partial',sector_check=capture)
    arrays['native0'] = matrix(p,p['h'],p['g'])
    arrays['native1'] = matrix(p,p['h'],np.zeros_like(p['g']))
    tag = propose(p,'raw')[3]
    strings = [cistring.make_strings(range(len(p['h'])),p[k]) for k in ('a','b')]
    maps = TotalSpin(len(p['h']),*strings).build(np.arange(len(tag)))
    arrays['w'] = vstack([u[np.argsort((abs(u)@tag)>0,kind='stable')] for u in maps]).T.toarray()
    filename = HERE/'proof.npz'
    np.savez_compressed(filename,**arrays)
    save('result.json',dict(target=TARGET,width=WIDTH,sectors=rows,source=solver.source,
                            upper=solver.source+max(r['bound'] for r in rows),
                            sha256=sha256(filename.read_bytes()).hexdigest()))


def nitrogen_controls():
    from model import Model, inputs
    from coverage import source_link
    from scan_geometries import points, quadrupole
    p,v,_ = inputs()
    other = next(p for p in points()['N2'] if p['r']==1.4)
    catalog = json.loads((HERE.parent/'two-hole-study/catalog.json').read_bytes())
    hashes = {row['id']:row['integral_sha256'] for row in catalog['datasets']}
    v_other,_ = quadrupole(other,hashes)
    records = []
    for distance, case, field in ((1.2,p,v),(1.4,other,v_other)):
        model = Model(case,field)
        source, *_ = source_link(model,case,field,WIDTH)
        for name, check in [('frozen',sector_coverage),('corrected',verify_sector)]:
            rows = [check(s,WIDTH,BUDGET-source['bound'],amplitude=1e-10)[0] for s in model.sectors]
            records.append(dict(distance=distance,method=name,routes=[r['route'] for r in rows],
                                accepted=all(r['route']!='rejected' for r in rows),
                                evaluatedLeafMax=source['bound']+max(r['bound'] for r in rows)))
    save('nitrogen.json',records)


if __name__ == '__main__':
    if sys.argv[1:]==['--audit']:
        sys.path.insert(0, str(HERE.parent / 'eight-block-study'))
        from audit import verify
        verify(HERE)
    elif sys.argv[1:]==['--nitrogen']:
        nitrogen_controls()
    else:
        proof(next(p for name,p in cases() if name==TARGET))
