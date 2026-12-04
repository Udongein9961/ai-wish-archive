"""Independent rational verification of every closed interval, using the saved binary64 matrices."""
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json
import sys
from time import perf_counter
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'gap-study'))
from integer_audit import dyadic,combine,product,trans,upper


def add(a,b):
    return combine(a,b,1)


def sub(a,b):
    return combine(a,b,-1)


def scale(a,c):
    c=F(c)
    assert c.denominator&(c.denominator-1)==0
    return a[0]*c.numerator,a[1]+c.denominator.bit_length()-1


def rounded(a,exponent):
    ints,k=a
    steps=k-exponent
    if steps<=0:
        return ints*(1<<-steps)
    return (ints+(1<<(steps-1)))//(1<<steps)


def center_upper(z):
    a=abs(z)
    return isqrt(int(a.sum(0).max())*int(a.sum(1).max()))+1


def root_upper(x,degree):
    # Integer binary search for an upward rounded d-th root on a 40-bit grid.
    unit=1<<40
    target=x.numerator*unit**degree
    lo,hi=0,unit
    while hi**degree*x.denominator<target:
        hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if mid**degree*x.denominator>=target:
            hi=mid
        else:
            lo=mid
    return F(hi,unit)


def residual_upper(a):
    simple=upper(a)
    if simple<F(6,10**10):
        return simple
    # Bound M=2**30 R via a small fixed-point matrix. Integer dot products
    # below 2**53 are exact even when evaluated by binary64 BLAS.
    frac=20
    unit=1<<frac
    z=rounded(a,30+frac)
    n=max(z.shape)
    rounding=(n+1)//2
    err=0
    best=simple
    degree=1
    for _ in range(6):
        magnitude=int(abs(z).max())
        if n*magnitude*magnitude<2**53:
            f=z.astype(np.float64)
            dots=(f.T@f).astype(np.int64)
        else:
            zz=z.astype(object)
            dots=zz.T@zz
        size=center_upper(z)
        err=(err*(2*size+err)+unit-1)//unit+rounding
        z=(dots+unit//2)//unit
        degree*=2
        cap=root_upper(F(center_upper(z)+err,unit),degree)+F(rounding,unit)
        best=min(best,cap/(1<<30))
        if best<F(93,10**11):
            break
    return best


def floor(q):
    gram=product(trans(q),q)
    eta=upper(sub(gram,dyadic(np.eye(len(q[0])))))
    # sqrt(1-eta) >= 1-eta.
    assert eta<1
    return 1-eta


def defect(h,d,q):
    return sub(product(h,q),product(q,d))


def block_mat(mats):
    sizes=list(map(len,mats))
    out=np.zeros((sum(sizes),sum(sizes)))
    off=0
    for n,a in zip(sizes,mats,strict=True):
        out[off:off+n,off:off+n]=a
        off+=n
    return out


def interval_caps(h,s,d,ds,width,row,lookup):
    if row['route']=='direct':
        return [max(upper(add(sub(h,d),scale(sub(s,ds),t))) for t in (-width,width))]
    assert row['route']=='covered'
    nodes={}
    for t,witness in lookup.items():
        q=dyadic(witness)
        sl=defect(s,ds,q)
        res=add(defect(h,d,q),scale(sl,t))
        nodes[t]=(q,sl,res,residual_upper(res),floor(q))
    prev=-width
    caps=[]
    for entry in row['leaves']:
        l,r=F(entry['lo']),F(entry['hi'])
        assert l==prev and l<r
        prev=r
        qa,sa,ra,ca,fa=nodes[l]
        qb,sb,rb,cb,fb=nodes[r]
        middle=scale(add(add(ra,rb),scale(sub(sa,sb),r-l)),F(1,2))
        low=min(fa,fb)-upper(sub(qa,qb))/2
        assert low>0
        caps.append(max(ca,cb,residual_upper(middle))/low)
    assert prev==width
    return caps


def verify(directory=HERE):
    start=perf_counter()
    raw=(directory/'proof.npz').read_bytes()
    manifest=json.loads((directory/'result.json').read_bytes())
    assert sha256(raw).hexdigest()==manifest['sha256']
    width=F(manifest['width'])
    caps=[]
    records=[]
    with np.load(directory/'proof.npz',allow_pickle=False) as z:
        w=dyadic(z['w'])
        full=[dyadic(z['native'+str(k)]) for k in (0,1)]
        sectors=manifest['sectors']
        for k in ('native0','native1'):
            assert np.array_equal(z[k],z[k].T)
        hs=[dyadic(block_mat([z[f's{i}_{key}'] for i in range(len(sectors))])) for key in ('h','slope')]
        errors=[upper(defect(h,d,w)) for h,d in zip(full,hs,strict=True)]
        source=(errors[0]+width*errors[1])/floor(w)
        for i,row in enumerate(sectors):
            base='s'+str(i)+'_'
            for key in ('h','slope','d','ds'):
                a=z[base+key]
                assert np.array_equal(a,a.T)
            h,s,d,ds=[dyadic(z[base+k]) for k in ('h','slope','d','ds')]
            lookup={t:z[base+'q'+str(j)] for j,t in enumerate(map(F,row['times']))}
            pieces=interval_caps(h,s,d,ds,width,row,lookup)
            caps.extend(pieces)
            segment=list(map(float,pieces))
            records.append(segment)
            print('verified sector',i,'pieces',len(segment),'max',max(segment),flush=True)
    bound=source+max(caps)
    assert bound<F(1,10**9)
    out=dict(inputHash=manifest['sha256'],auditSeconds=perf_counter()-start,source=float(source),sectors=records,
             upper=float(bound),upperRational=str(bound),sourceRational=str(source))
    (directory/'audit.json').write_text(json.dumps(out,indent=2)+'\n')
    print('certified',float(bound),'source',float(source),flush=True)


if __name__=='__main__':
    verify()
