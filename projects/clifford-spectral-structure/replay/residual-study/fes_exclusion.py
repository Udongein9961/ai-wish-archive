"""Certify failure of native orbital-sign cuts using exact centered moments or inertia."""
from fractions import Fraction
from math import isqrt
from dispatch_checks import transfer_cases
from experiment import cistring, matrix, np, propose, save
from integer_audit import dyadic

BUDGET = Fraction(1,10**9)


def ceil_sqrt(n):
    return isqrt(n-1)+1 if n else 0


def moment_lower(raw, exponent, omitted):
    n = len(raw)
    centered = n*raw-np.trace(raw)*np.eye(n,dtype=object)
    total = int((centered**2).sum())
    removed = int((centered[omitted]**2).sum())
    denom = n*(1<<exponent)*ceil_sqrt(n)*(ceil_sqrt(total)+ceil_sqrt(total-removed))
    return Fraction(removed,denom) if denom else Fraction(0)


def count_below(raw, exponent, t):
    # The sign changes of successive leading principal minors give the inertia.
    mat = raw*t.denominator-(t.numerator<<exponent)*np.eye(len(raw),dtype=object)
    previous = 1
    count = 0
    for i in range(len(raw)):
        pivot = mat[i,i]
        if pivot==0:
            return None
        count += int((pivot<0)!=(previous<0))
        if i+1<len(raw):
            block = mat[i+1:,i+1:]*pivot - np.outer(mat[i+1:,i],mat[i,i+1:])
            mat[i+1:,i+1:] = block//previous
        previous = pivot
    return count


def inertia_witness(raw,k,cut,uncut_eigs,cut_eigs):
    idx = int(np.argmax(abs(uncut_eigs-cut_eigs)))
    first,second = (raw,cut) if uncut_eigs[idx]<cut_eigs[idx] else (cut,raw)
    lo,hi = sorted(map(float,(uncut_eigs[idx],cut_eigs[idx])))
    if hi-lo<=float(BUDGET):
        return None
    for w in (.5,.25,.75):
        t = Fraction.from_float(lo+w*(hi-lo-float(BUDGET)))
        left = count_below(first,k,t)
        right = count_below(second,k,t+BUDGET)
        if left is not None and right is not None and left>right:
            return dict(lowerMatrix='native' if first is raw else 'cut',t=str(t),
                        nativeIndex=idx,belowFirst=left,belowSecondShifted=right)
    return None


def check(p):
    h = matrix(p,p['h'],p['g'])
    assert np.array_equal(h,h.T)
    raw,k = dyadic(h)
    n = len(p['h'])
    a,b = [cistring.make_strings(range(n),p[key]) for key in ('a','b')]
    state = (a[:,None]^b).ravel()
    native = np.linalg.eigvalsh(h)
    preferred = propose(p,'raw')[-1]
    rows = []
    # Complementary masks differ by the fixed total-electron parity.
    for mask in range(1,1<<(n-1)):
        tag = np.bitwise_count(state & mask)%2
        omitted = tag[:,None]!=tag
        assert omitted.any()
        lower = moment_lower(raw,k,omitted)
        row = dict(mask=mask,momentLower=str(lower),lower=float(lower))
        if lower>BUDGET:
            row['route'] = 'moment'
        else:
            cut = np.where(omitted,0,raw)
            e = np.sort(np.concatenate([np.linalg.eigvalsh(h[np.ix_(tag==j,tag==j)]) for j in (0,1)]))
            proof = inertia_witness(raw,k,cut,native,e)
            row.update(route='inertia' if proof else 'unresolved',inertia=proof,
                       sampledDiscardError=float(abs(e-native).max()))
        rows.append(row)
    return dict(dimension=len(h),selectedMask=int(preferred),masks=rows)


if __name__=='__main__':
    save('fes-exclusion.json',{name:check(p) for name,p in transfer_cases() if p['family']=='FeS'})
