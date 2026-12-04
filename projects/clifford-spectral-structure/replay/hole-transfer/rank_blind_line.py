"""Recover equal-magnitude signed lines from matrices alone, then verify dyadically."""
from fractions import Fraction as F
import json
from time import perf_counter_ns
import numpy as np
from rank_spin_line import HERE,SPAN,assemble,cases,dyadic,add,scale,sqrt_upper


def canonical(z):
    z=z*np.sign(z[np.flatnonzero(z)[0]])
    return tuple(map(int,z))


def discover(h,v):
    q=np.linalg.eigh(h)[1]
    margin=F(float(np.max(abs(h))))/10**12
    dyads=None
    lines={}
    for col in q.T:
        top=max(abs(col))
        mask=abs(col)>top*.5
        if np.count_nonzero(mask)<3:
            continue
        z=np.where(mask,np.sign(col),0.)
        if max(abs(col-top*z))>1e-6*top:
            continue
        key=canonical(z)
        if key in lines:
            continue
        if dyads is None:
            dyads=[dyadic(a) for a in (h,v)]
        u=np.array(key,dtype=object)
        m=int(u@u)
        leaks=[]
        for a,bits in dyads:
            au=a@u
            leaks.append((m*au-(u@au)*u,bits))
        sq=[]
        for t in (-SPAN,SPAN):
            x,bits=add(leaks[0],scale(leaks[1],F(t)))
            sq.append(F(x@x,m**3*(1<<(2*bits))))
        cap=2*sqrt_upper(max(sq))
        if cap<margin:
            lines[key]=str(cap)
    return lines


def main():
    expected=json.loads((HERE/'rank-spin-line.json').read_bytes())
    results={}
    rng=np.random.default_rng(438065)
    for name,p in cases():
        n=len(p['h'])
        h,v=assemble(p)
        z=np.fliplr(np.diag((-1.)**np.arange(n))).ravel()
        ns=[]
        for _ in range(5):
            start=perf_counter_ns()
            found=discover(h,v)
            ns.append(perf_counter_ns()-start)
        key=canonical(z)
        if key in found:
            assert found[key]==expected[name]['gapCap']
        perm=rng.permutation(len(h))
        signs=rng.choice([-1.,1.],len(h))
        def relabel(a):
            return a[np.ix_(perm,perm)]*np.outer(signs,signs)
        scrambled=discover(relabel(h),relabel(v))
        rotated=np.linalg.qr(rng.normal(size=h.shape))[0]
        def rotate(a):
            x=rotated.T@a@rotated
            return (x+x.T)*.5
        dense=discover(rotate(h),rotate(v))
        results[name]=dict(recovered=key in found,permuted=canonical(z[perm]*signs) in scrambled,
                           total=len(found),rotatedTotal=len(dense),ns=ns,
                           lines=[dict(z=k,cap=value) for k,value in found.items()])
    (HERE/'rank-blind-line.json').write_text(json.dumps(results,indent=2)+'\n')
    print([(k,v['recovered'],v['permuted'],v['total'],v['rotatedTotal']) for k,v in results.items()])


if __name__=='__main__':
    main()
