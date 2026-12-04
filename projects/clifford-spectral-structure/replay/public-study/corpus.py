"""Common experiment inputs, exact support extraction, and independent oracles."""
import ast
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WAVES = 'db1 db2 db4 db8 sym4 sym8 coif1 coif3 bior2.2 bior4.4 bior6.8 rbio2.2'.split()
GAINS = [(1., 1.)] + [(1 + i/128, 1 - i/64) for i in range(1, 16)]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cases():
    data = ast.literal_eval((HERE / 'hamiltonians.txt').read_text(encoding='utf-8'))
    chem, excluded = [], {}
    for name, (_, n, terms, _, energy, _) in sorted(data.items()):
        if not 1 <= n <= 8:
            excluded[name] = f'{n} sites'
        elif any(p.count('Y') % 2 and c for p, c in terms.items()):
            excluded[name] = 'complex matrix'
        else:
            chem.append(dict(name=name, domain='chem', n=n, terms=terms, energy=energy))
    wave = [dict(name=k, domain='wave', n=6, **v) for k, v in sorted(
        json.loads((HERE / 'filters.json').read_text()).items())]
    assert set(WAVES) == {s['name'] for s in wave}
    for group in (chem, wave):
        for i, s in enumerate(group):
            s['split'] = 'discovery' if i % 2 == 0 else 'holdout'
    return chem + wave, excluded


def chem_terms(case):
    labels, values = [], []
    for word, c in case['terms'].items():
        if c == 0:
            continue
        x = int(''.join('1' if v in 'XY' else '0' for v in word), 2)
        z = int(''.join('1' if v in 'ZY' else '0' for v in word), 2)
        assert word.count('Y') % 2 == 0
        labels.append(x | (z << case['n']))
        values.append((-1)**(word.count('Y')//2) * c)
    return np.array(labels), np.array(values)


def wave_rows(case):
    size = 2**case['n']
    taps = np.asarray([case['lo'], case['hi']])
    rows = np.zeros((2, size))
    rows[:, (taps.shape[1]//2 - np.arange(taps.shape[1])) % size] = taps
    return rows


def wave_matrix(case):
    rows = wave_rows(case)
    size = rows.shape[1]
    cols = (np.arange(size)[None, :] - 2*np.arange(size//2)[:, None]) % size
    return rows[:, cols].reshape(size, size)


def decompose(matrix):
    """Exact dyadic Walsh coefficients along XOR diagonals; convert only at output."""
    size = len(matrix)
    vals, inv = np.unique(matrix, return_inverse=True)
    ratios = [float(v).as_integer_ratio() for v in vals]
    den = max(b for _, b in ratios)
    nums = [a*(den//b) for a,b in ratios]
    dtype = np.int64 if size*max(map(abs, nums)) < 2**62 else object
    ints = np.array(nums,dtype=dtype)[inv].reshape(matrix.shape)
    cols = np.arange(size)
    w = ints[cols[:,None] ^ cols, cols].copy()
    step = 1
    while step < size:
        parts = w.reshape(size,-1,2,step)
        a, b = parts[:,:,0].copy(), parts[:,:,1].copy()
        parts[:,:,0], parts[:,:,1] = a+b, a-b
        step *= 2
    x, z = np.nonzero(w)
    return {int(i+size*j): int(w[i,j])/(den*size) for i,j in zip(x,z)}


def features(case, repeated):
    n = case['n']
    if case['domain'] == 'chem':
        labels, c = chem_terms(case)
        diag = (labels & (2**n-1)) == 0
        return labels.tolist(), c*diag, c*~diag
    a = wave_matrix(case)
    if not repeated:
        d = decompose(a)
        return list(d), np.array(list(d.values())), np.zeros(len(d))
    parts = []
    for band in (0,1):
        b = a.copy()
        b[(1-band)*len(b)//2:(2-band)*len(b)//2] = 0
        parts.append(decompose(b))
    labels = sorted(parts[0].keys() | parts[1].keys())
    return labels, *(np.array([d.get(u,0.) for u in labels]) for d in parts)


def chem_matrix(case):
    labels, c = chem_terms(case)
    size = 2**case['n']
    idx = np.arange(size)
    sign = np.array([(-1)**i.bit_count() for i in range(size)])
    a = np.zeros((size,size))
    for u, v in zip(labels,c):
        a[idx ^ (u % size),idx] += v * sign[idx & (u//size)]
    return a


def oracle_parts(case):
    """Different construction: actual complex Pauli Kronecker factors or library DWT."""
    if case['domain'] == 'chem':
        matrices = {'I': np.eye(2), 'X': np.array([[0,1],[1,0]]),
                    'Y': np.array([[0,-1j],[1j,0]]), 'Z': np.diag([1,-1])}
        a = np.zeros((2**case['n'],)*2)
        for word, c in case['terms'].items():
            b = np.array([[1.]])
            for ch in word:
                b = np.kron(b,matrices[ch])
            assert not np.any(b.imag)
            a += c*b.real
        d = np.diag(np.diag(a))
        return d,a-d
    import pywt
    assert pywt.__version__ == '1.8.0'
    lo,hi = pywt.dwt(np.eye(2**case['n']),case['name'], mode='periodization',axis=0)
    return np.vstack((lo,np.zeros_like(hi))),np.vstack((np.zeros_like(lo),hi))


if __name__ == '__main__':
    import pywt
    assert pywt.__version__ == '1.8.0'
    result = {}
    for name in WAVES:
        w = pywt.Wavelet(name)
        result[name] = dict(lo=w.dec_lo, hi=w.dec_hi, orthogonal=w.orthogonal)
    (HERE/'filters.json').write_text(json.dumps(result,indent=2)+'\n')
