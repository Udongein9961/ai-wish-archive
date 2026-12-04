"""Full-spectrum solvers for native input and coefficient-aware structure discovery."""
from fractions import Fraction

import numpy as np
from corpus import chem_terms, wave_matrix, wave_rows


def walsh(w):
    step = 1
    while step < w.shape[1]:
        v = w.reshape(len(w),-1,2,step)
        a,b = v[:,:,0].copy(),v[:,:,1].copy()
        v[:,:,0],v[:,:,1] = a+b,a-b
        step *= 2


def chemical(case, exact):
    labels,c = chem_terms(case)
    size = 2**case['n']
    flips,inv = np.unique(labels % size,return_inverse=True)
    denominator = 1
    if exact:
        ratios = [float(x).as_integer_ratio() for x in c]
        denominator = max(b for _,b in ratios)
        nums = [a*(denominator//b) for a,b in ratios]
        c = np.array(nums,dtype=np.int64 if max(map(abs,nums))*size < 2**62 else object)
    w = np.zeros((len(flips),size),dtype=c.dtype)
    w[inv,labels//size] = c
    walsh(w)
    cols = np.arange(size)
    a = np.zeros((size,size),dtype=w.dtype)
    a[flips[:,None] ^ cols,cols] = w
    numer = a if exact else None
    if exact:
        a = a.astype(float)/denominator
    diag = np.diag(np.diag(a))
    return (diag,a-diag),numer,denominator


def native(case,exact):
    if case['domain']=='chem':
        return chemical(case,exact)
    a = wave_matrix(case)
    low = a.copy()
    low[len(a)//2:] = 0.
    return (low,a-low),None,1


def components(mask):
    left = np.ones(len(mask),dtype=bool)
    groups = []
    while np.any(left):
        i = int(np.argmax(left))
        left[i] = False
        queue = [i]
        for v in queue:
            nbrs = np.flatnonzero(mask[v] & left)
            left[nbrs] = False
            queue.extend(nbrs.tolist())
        groups.append(np.array(sorted(queue)))
    return groups


def block_solver(parts,groups,driver='numpy'):
    # Batch equal-size sectors for LAPACK. Singletons use an absolute value.
    buckets = {}
    for ix in groups:
        buckets.setdefault(len(ix),[]).append(ix)
    blocks = []
    for width,group in buckets.items():
        if len(group)==1 and width==len(parts[0]):
            blocks.append(tuple(p[None,:,:] for p in parts))
        else:
            ix = np.asarray(group)
            blocks.append(tuple(p[ix[:,:,None],ix[:,None,:]] for p in parts))
    def solve(x,y):
        values = []
        for a,b in blocks:
            h = x*a+y*b
            if h.shape[1]==1:
                eig = h.ravel()
            elif h.shape[1]==2:
                center = (h[:,0,0]+h[:,1,1])/2
                gap = np.hypot((h[:,0,0]-h[:,1,1])/2,h[:,0,1])
                eig = np.r_[center+gap,center-gap]
            elif driver=='numpy':
                eig = np.linalg.eigvalsh(h).ravel()
            else:
                from scipy.linalg import eigvalsh
                eig = np.concatenate([eigvalsh(m,driver=driver,check_finite=False) for m in h])
            values.append(abs(eig))
        return np.sort(np.concatenate(values))
    return solve


def certified_groups(parts,numer,denominator,allow_cut):
    a,b = parts
    strict = components((a!=0) | (b!=0))
    if not allow_cut:
        return strict,0.,strict
    scale = max(1.,float(np.max(abs(a))),float(np.max(abs(b))))
    threshold = 2**-42 * scale / len(a)
    groups = components((abs(a)>threshold) | (abs(b)>threshold))
    if len(strict)==len(groups):
        return strict,0.,strict
    # The chemistry parameter multiplying every off-diagonal entry is y.
    # Sum removed entries exactly for the published binary64 coefficients.
    group_id = np.empty(len(a),int)
    for k,g in enumerate(groups):
        group_id[g] = k
    maximum = 0
    for i in range(len(a)):
        vals = numer[i,group_id!=group_id[i]]
        maximum = max(maximum,sum(abs(int(v)) for v in vals))
    bound = np.nextafter(float(Fraction(maximum,denominator)),np.inf) if maximum else 0.
    if bound > 2**-38 * scale:
        return strict,0.,strict
    return groups,float(bound),strict


def freq_plan(first,second,step):
    # Each output channel is a complete orbit. Fourier transform its polyphase rows.
    def symbol(rows):
        return np.fft.fft(rows.reshape(step,-1,step),axis=1).transpose(1,0,2)
    a,b = symbol(first),symbol(second)
    if step==1:
        return lambda x,y: np.sort(abs(x*a[:,0,0]+y*b[:,0,0]))
    if np.any(a[:,1]) or np.any(b[:,0]):
        if not np.any(a[:,0]) and not np.any(b[:,1]):
            return freq_plan(first[::-1],second[::-1],step)
        return lambda x,y: np.sort(np.linalg.svd(x*a+y*b,compute_uv=False).ravel())
    p,q = a[:,0],b[:,1]
    e0 = (abs(p)**2).sum(1)
    e1 = (abs(q)**2).sum(1)
    cross = abs((p*q.conj()).sum(1))
    det = abs(p[:,0]*q[:,1]-p[:,1]*q[:,0])
    def solve(x,y):
        t0,t1 = x*x*e0,y*y*e1
        hi = np.sqrt((t0+t1+np.hypot(t0-t1,2*abs(x*y)*cross))/2)
        lo = np.divide(abs(x*y)*det,hi,out=np.zeros_like(hi),where=hi!=0)
        return np.sort(np.r_[hi,lo])
    return solve


def orbit_plan(parts):
    # Test for an output-row permutation intertwining input shift by 1 or 2.
    # Keys use both parameter planes and canonical positive zero.
    n = len(parts[0])
    fingerprint = np.max(abs(parts[0]),axis=0)
    stack = None
    for step in (1,2):
        if not np.array_equal(fingerprint,np.roll(fingerprint,step)):
            continue
        if stack is None:
            stack = np.stack(parts,axis=1)
            stack[stack==0] = 0.
        ids = {row.tobytes():i for i,row in enumerate(stack)}
        if len(ids)!=n:
            return None
        perm = [ids.get(row.tobytes(),-1) for row in np.roll(stack,step,axis=2)]
        if min(perm)<0:
            continue
        seen,heads = set(),[]
        for i in range(n):
            if i in seen:
                continue
            heads.append(i)
            j = i
            length = 0
            while j not in seen:
                seen.add(j)
                j = perm[j]
                length += 1
            if length!=n//step:
                break
        else:
            if len(heads)==step:
                return freq_plan(parts[0][heads],parts[1][heads],step),step
    return None


def new_route(case,allow_cut=True):
    parts,numer,den = native(case,True)
    orbit = orbit_plan(parts)
    if orbit:
        return orbit[0],dict(route='cyclic',width=orbit[1],bound=0.)
    if all(np.array_equal(a,a.T) for a in parts):
        # Positive cut budget is currently certified only for a diagonal plane
        # plus a symmetric off-diagonal plane represented by dyadic integers.
        groups,bound,strict = certified_groups(parts,numer,den,allow_cut and numer is not None)
        return block_solver(parts,groups),dict(route='symmetric',sizes=list(map(len,groups)),
                                                strict=list(map(len,strict)),bound=bound)
    return lambda x,y: np.sort(np.linalg.svd(x*parts[0]+y*parts[1],compute_uv=False)),dict(route='svd')


def specialized(case,driver='numpy',groups=None,force_fft=False):
    if case['domain']=='wave':
        n = 2**case['n']
        if case['orthogonal'] and not force_fft:
            return lambda x,y: np.repeat(sorted((abs(x),abs(y))),n//2)
        rows = wave_rows(case)
        zero = np.zeros(n)
        return freq_plan(np.stack((rows[0],zero)),np.stack((zero,rows[1])),2)
    parts,_,_ = chemical(case,False)
    return block_solver(parts,groups if groups is not None else [np.arange(len(parts[0]))],driver)
