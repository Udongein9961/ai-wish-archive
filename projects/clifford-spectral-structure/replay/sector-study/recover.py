"""Recover and certify an affine occupation embedding from paired Pauli tables."""
from pathlib import Path
import sys
import itertools
import json
import gzip
import ast
from collections import defaultdict
from fractions import Fraction

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'distorted-scan'))
from common import check_lock
from scan import Layout, np
from chemistry import canonical_word

BUDGET = 1e-10


def masks(word):
    return (int(''.join('1' if c in 'XY' else '0' for c in word), 2),
            int(''.join('1' if c in 'ZY' else '0' for c in word), 2))


def coords(y, sites):
    value = y * 0
    for j, site in enumerate(sites):
        value |= ((y >> site) & 1) << j
    return value


def basis(values):
    pivots = {}
    for v in values:
        v = int(v)
        while v:
            k = v.bit_length() - 1
            if k not in pivots:
                pivots[k] = v
                break
            v ^= pivots[k]
    return list(pivots.values())


def occupation_labels(parent):
    n = len(next(iter(parent)))
    xs = basis(masks(w)[0] for w,c in parent.items() if c)
    zs = basis(z for z in range(1, 1 << n) if all((z & x).bit_count()%2 == 0 for x in xs))
    bits = np.arange(1 << n)
    parity = np.array([v.bit_count()%2 for v in range(1 << n)])
    labels = sum((parity[bits & z] << i for i,z in enumerate(zs)),start=np.zeros_like(bits))
    return zs, labels


def diagonal(terms):
    n = len(next(iter(terms)))
    vec = np.zeros(1 << n)
    for word, coef in terms.items():
        x,z = masks(word)
        if x == 0: vec[z] = coef
    from routes import walsh
    walsh(vec.reshape(1, -1))
    return vec


def exact_diagonal_distance(parent, target):
    """Permutation-invariant lower bound for every tested physical parity sector."""
    from routes import walsh
    def integer_diagonal(terms):
        entries=[(masks(w)[1],float(c).as_integer_ratio()) for w,c in terms.items() if not masks(w)[0]]
        den=max(d for _,(_,d) in entries)
        row=np.zeros((1,1<<len(next(iter(terms)))), dtype=object)
        for z,(v,d) in entries: row[0,z]=v*(den//d)
        walsh(row)
        return row.ravel(),den
    a,da=integer_diagonal(parent)
    b,db=integer_diagonal(target)
    _,labels=occupation_labels(parent)
    if len(a)//(1+labels.max()) != len(b): return None
    den=max(da,db)
    b=np.sort(b)*(den//db)
    distances=[max(abs(np.sort(a[labels==k])*(den//da)-b)) for k in range(1+labels.max())]
    return Fraction(min(distances),den)


def map_terms(parent, states, sites):
    n = len(sites)
    columns = [int(states[1 << i] ^ states[0]) for i in range(n)]
    origin = int(states[0])
    pairs = []
    for word in parent:
        x,z = masks(word)
        lx = coords(x, sites)
        if int(states[lx]) ^ origin != x: raise ValueError('nonconserving parent term')
        lz = sum(((column & z).bit_count()%2) << i for i,column in enumerate(columns))
        power = (x & z).bit_count() - (lx & lz).bit_count()
        assert power%2 == 0
        sign = -1 if ((origin & z).bit_count()+power//2)%2 else 1
        pairs.append((canonical_word(lx,lz,n), sign, lx))
    return pairs


def phase_candidates(pairs, parent, target, n, tolerance):
    acc = defaultdict(float)
    for (word,sign,x), coef in zip(pairs,parent.values(),strict=True):
        acc[word,x] += sign*coef
    checks = {}
    for (word,x), coef in acc.items():
        actual = target.get(word,0.)
        if abs(abs(coef)-abs(actual)) > tolerance: return []
        if abs(coef) > tolerance:
            bit = int((coef < 0) != (actual < 0))
            if x in checks and checks[x] != bit: return []
            checks[x] = bit
    return [g for g in range(1 << n) if all((g & x).bit_count()%2 == bit for x,bit in checks.items())]


def exact_difference(pairs, parent, target, phase):
    residual = {word: -Fraction(c) for word,c in target.items()}
    for (word,sg,x), c in zip(pairs,parent.values(),strict=True):
        sign = -sg if (phase & x).bit_count()%2 else sg
        residual[word] = residual.get(word,0) + sign * Fraction(c)
    return sum(map(abs,residual.values()))


def search(parent,target,tolerance=BUDGET):
    n = len(next(iter(parent)))
    q = len(next(iter(target)))
    diag = diagonal(parent)
    low = diagonal(target)
    zs, labels = occupation_labels(parent)
    result = dict(n=n,q=q,generators=zs,sectorCount=1 << len(zs),diagonalMatches=0)
    if n-len(zs) != q:
        return dict(result,reason='width')
    found = []
    ids = np.arange(1 << q)
    best = float('inf')
    for sector in range(1 << len(zs)):
        members = np.flatnonzero(labels==sector)
        delta = float(np.max(abs(np.sort(diag[members])-np.sort(low))))
        best = min(best,delta)
        if delta > tolerance: continue
        result['diagonalMatches'] += 1
        for kept in itertools.combinations(range(n),q):
            for sites in (kept, kept[::-1]):
                codes = coords(members,sites)
                if len(np.unique(codes)) != len(members): continue
                lookup = members[np.argsort(codes)]
                for shift in np.flatnonzero(abs(diag[lookup]-low[0])<=tolerance):
                    states = lookup[ids^shift]
                    if np.max(abs(diag[states]-low)) > tolerance: continue
                    pairs = map_terms(parent,states,sites)
                    for phase in phase_candidates(pairs,parent,target,q,tolerance):
                        err = exact_difference(pairs,parent,target,phase)
                        if err <= Fraction.from_float(tolerance):
                            found.append(dict(sector=sector,sites=list(sites),shift=int(shift),phase=phase,
                                              origin=int(states[0]),columns=[int(states[i]^states[0]) for i in 1<<np.arange(q)],
                                              residual=float(err),dyadic=[err.numerator,err.denominator]))
                    if found: return dict(result,witness=found[0],bestDiagonal=best)
    return dict(result,bestDiagonal=best,reason='no coefficient witness')


def near_sector(parent,target):
    n=len(next(iter(parent)))
    q=len(next(iter(target)))
    zs,_=occupation_labels(parent)
    if len(zs)>=n-q: return None
    flips=defaultdict(Fraction)
    for w,c in parent.items(): flips[masks(w)[0]]+=abs(Fraction(c))
    def leakage(z): return sum(v for x,v in flips.items() if (z&x).bit_count()%2)
    candidates=sorted(range(1,1<<n),key=lambda z:(leakage(z),z))
    for z in candidates:
        if len(basis(zs+[z]))>len(zs): zs.append(z)
        if len(zs)==n-q: break
    kept={w:c for w,c in parent.items() if all((masks(w)[0]&z).bit_count()%2==0 for z in zs)}
    loss=sum(abs(Fraction(c)) for w,c in parent.items() if w not in kept)
    if loss>Fraction(1e-4): return None
    result=search(kept,target,1e-4)
    if 'witness' not in result: return None
    gap=exact_diagonal_distance(kept,target)
    return dict(witness=result['witness'],generators=result['generators'],
                removedParentL1=float(loss),diagonalLower=float(gap))


def load():
    check_lock()
    low = ast.literal_eval((HERE.parent/'public-study/hamiltonians.txt').read_text())
    parents = json.loads(gzip.decompress((HERE/'parents.json.gz').read_bytes()))
    return {k:(s['terms'],low[k][2]) for k,s in parents.items()}


if __name__=='__main__':
    from time import perf_counter
    records = {}
    for name,(parent,target) in load().items():
        start = perf_counter()
        rec = search(parent,target)
        if 'witness' not in rec:
            loose = search(parent,target,1e-4)
            if 'witness' in loose: rec['approximate'] = loose['witness']
            elif rec['reason']=='width':
                near=near_sector(parent,target)
                if near:
                    rec['nearSector']=near
                    rec['approximate']=near['witness']
        rec['seconds'] = perf_counter()-start
        gap=exact_diagonal_distance(parent,target)
        if gap is not None:
            rec['diagonalLower']=float(gap)
            rec['diagonalLowerDyadic']=[gap.numerator,gap.denominator]
        records[name] = rec
        print(name,rec,flush=True)
    (HERE/'witnesses.json').write_text(json.dumps(records,indent=2)+'\n')
