"""Predict setup plus N spectra from previously measured molecular pencils."""
import gzip
import json
from hashlib import sha256
from pathlib import Path
from statistics import median

from bench_transfer import grid
from cohort import AffineHole, ROOT
from pencil_checks import HERE, WIDTH, ClusterPencil, FixedPencil, np
from scan_geometries import points, quadrupole


SPAN = 10 * WIDTH
ARTIFACT = HERE / 'horizon-training.json'
HORIZONS = (1, 129, 513, 2049)
TEST_AXES = {'transverse': (1, 0, 0), 'xz30': (1, 0, np.sqrt(3)), 'oblique': (1, 2, 3)}


class Probe(ClusterPencil):
    max_depth = 0


def from_assembled(cls, fixed, width):
    model = cls.__new__(cls)
    model.h, model.v, model.e = fixed.h, fixed.v, fixed.e
    model.construct(width)
    return model


def signature(groups):
    # Number of levels belonging to blocks of each size, including singletons.
    sizes = np.array([len(g) for g in groups])
    return (np.bincount(sizes, weights=sizes, minlength=37) / 36).tolist()


def pilot(fixed):
    s = from_assembled(Probe, fixed, SPAN / 8).segments[0]
    return signature(s.groups) if s is not None else None


def distance(a, b):
    if a is None or b is None:
        return float(a != b) * 2
    return sum(abs(x-y) for x, y in zip(a, b, strict=True))


def choose(records, p, v, n, use_pilot):
    if n == 1:
        return 'hole', AffineHole(p, direction=v)
    fixed = FixedPencil(p, SPAN, direction=v)
    shape = signature(fixed.groups)
    use_pilot = use_pilot and n >= 513
    probe = pilot(fixed) if use_pilot else None
    ranks = []
    for row in records:
        d = distance(shape, row['fixed'])
        if use_pilot:
            d += distance(probe, row['probe'])
        ranks.append(d)
    # Include ties at the third neighbour. No dependence on archive ordering.
    cutoff = sorted(ranks)[2] + 1e-12
    savings = [n*(r['fixedStep']-r['localStep'])-r['localPrep']
               for d, r in zip(ranks, records, strict=True) if d <= cutoff]
    if median(savings) > 0:
        return 'local', from_assembled(ClusterPencil, fixed, SPAN)
    return 'fixed', fixed


def inputs(axis):
    catalog = json.loads((ROOT/'two-hole-study/catalog.json').read_bytes())
    hashes = {r['id']: r['integral_sha256'] for r in catalog['datasets']}
    axis = None if axis is None else np.asarray(axis) / np.linalg.norm(axis)
    for original in points()['N2']:
        p = dict(original, a=5, b=1)
        v, digest = quadrupole(p, hashes, axis=axis)
        yield p, v, digest


def train():
    records, sources = [], {}
    for name, axis in [('pencil', None), ('tilted', (1, 0, 1))]:
        path = HERE / (name+'-times.json.gz')
        sources[name] = sha256(path.read_bytes()).hexdigest()
        with gzip.open(path, 'rt') as f:
            raw = json.load(f)
        assert np.array_equal(raw['grid'], grid()*10)
        for p, v, digest in inputs(axis):
            fixed = FixedPencil(p, SPAN, direction=v)
            row = dict(train=name, r=p['r'], archive=digest, fixed=signature(fixed.groups),
                       probe=pilot(fixed))
            trials = raw['cases'][str(p['r'])]['trials']
            for mode, key in [('selected', 'local'), ('fixed', 'fixed')]:
                runs = [r for r in trials if r['mode'] == mode]
                row[key+'Step'] = median(sum(r['steps'])/len(r['steps']) for r in runs)
                if key == 'local':
                    row['localPrep'] = median(r['prep'] for r in runs)
            records.append(row)
    ARTIFACT.write_text(json.dumps(dict(policyHash=sha256(Path(__file__).read_bytes()).hexdigest(),
                        trainingHashes=sources, axes={k:list(v) for k,v in TEST_AXES.items()},
                        horizons=HORIZONS, records=records), indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    train()
