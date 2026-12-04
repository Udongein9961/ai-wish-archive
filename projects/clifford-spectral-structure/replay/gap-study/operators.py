"""Load the two fixed failures and replay or propose a parity using only integrals."""
from pathlib import Path
import sys
import json
from hashlib import sha256

HERE = Path(__file__).resolve().parent
ROT = HERE.parent / 'rotation-study'
sys.path.insert(0, str(ROT))
from common import NativeSector, SupportLookup, cistring, freeze, np, rotate
from hard_cases import seeds
from recovery import frame
from refine import fit
from verify import symmetric


FILES = {'N2': 'N2_1.2000.npz', 'O2': 'O2_2.0000.npz'}
HASHES = {'N2': '1309f928b559d43121fde6df42a7d6d05c321401c2a160d5b958eca853bc8341',
          'O2': '500c9f8c795ff28beb5f986e31b3a36a5e2937e9c9dfc721ada7abc862bcd0c9'}


def case(name):
    freeze()
    path = ROT / 'cases' / FILES[name]
    assert sha256(path.read_bytes()).hexdigest() == HASHES[name]
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k].item() if z[k].ndim == 0 else z[k] for k in z}


def propose(p, mode):
    h, g = p['h'], p['g']
    m = len(h)
    strings = [cistring.make_strings(range(m), p[k]) for k in ('a','b')]
    tab = SupportLookup(m, *strings)
    if mode == 'replay':
        raw = (ROT/'hard-cases.json').read_bytes()
        assert sha256(raw).hexdigest() == '05a496defad77c92c13bff5fe970c9ae165e541292b2cd02f87c031df62b5fbd'
        trial = min(json.loads(raw)[p['family']]['trials'], key=lambda t: t['upper'])
        _, _, hh, gg, q = next(s for s in seeds(h,g) if s[:2] == (trial['alpha'],trial['angle']))
        mask = trial['mask'] - 1
    else:
        if mode not in ('raw','aligned','fitted'):
            raise ValueError(mode)
        hh,gg,q = (h,g,np.eye(m)) if mode == 'raw' else frame(h,g,True)
        weights = np.bincount(tab.code, weights=np.abs(np.r_[hh.ravel(),gg.ravel()]), minlength=tab.code_count)
        mask = int(np.argmin(tab.flip @ weights))
    if mode in ('replay','fitted'):
        hh,gg,q = fit(hh,gg,q,tab.flip[[mask]],tab.code)
    ix = tab.flip[mask,tab.state]
    assert 0 < ix.sum() < len(ix)
    return hh,gg,q,ix,mask+1


def matrix(p,h,g):
    return symmetric(NativeSector(len(h),p['a'],p['b']).matrix(h,g))


def blocks(mat,ix):
    return mat[np.ix_(ix,ix)], mat[np.ix_(~ix,~ix)], mat[np.ix_(ix,~ix)]
