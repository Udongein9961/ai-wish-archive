"""Rotation control using ordinary simultaneous approximate eigenvectors, with exact residuals."""
from fractions import Fraction as F
import json
from time import perf_counter_ns
import numpy as np
from rank_spin_line import HERE,SPAN,assemble,cases,dyadic,sqrt_upper,add,scale


def discover(h,v):
    margin=F(float(np.max(abs(h))))/10**12
    q=np.linalg.eigh(h)[1]
    parts=[]
    for a in (h,v):
        aq=a@q
        parts.append(aq-q*(q*aq).sum(axis=0))
    scores=np.maximum(*[np.linalg.norm(parts[0]+t*parts[1],axis=0) for t in (-SPAN,SPAN)])
    ids=np.flatnonzero(scores<float(margin))
    if not ids.size:
        return []
    mats=[dyadic(a) for a in (h,v)]
    lines=[]
    for i in ids:
        # The integer numerators represent the very same line as the binary LAPACK vector.
        z=dyadic(q[:,i])[0]
        norm=z@z
        leaks=[]
        for a,bits in mats:
            az=a@z
            leaks.append((norm*az-(z@az)*z,bits))
        squares=[]
        for t in (-SPAN,SPAN):
            x,bits=add(leaks[0],scale(leaks[1],F(t)))
            squares.append(F(x@x,norm**3*(1<<(2*bits))))
        cap=2*sqrt_upper(max(squares))
        if cap<margin:
            lines.append((q[:,i],cap))
    return lines


def main():
    rng=np.random.default_rng(438065)
    out={}
    for name,p in cases():
        h,v=assemble(p)
        n=len(p['h'])
        z=np.fliplr(np.diag((-1.)**np.arange(n))).ravel()/np.sqrt(n)
        # Consume the identical permutation and signs as the preceding rotation control.
        rng.permutation(len(h))
        rng.choice([-1.,1.],len(h))
        r=np.linalg.qr(rng.normal(size=h.shape))[0]
        def rotate(a):
            b=r.T@a@r
            return (b+b.T)*.5
        row={}
        for tag,a,b,target in [('native',h,v,z),('rotated',rotate(h),rotate(v),r.T@z)]:
            clocks=[]
            for _ in range(5):
                start=perf_counter_ns()
                found=discover(a,b)
                clocks.append(perf_counter_ns()-start)
            row[tag]=dict(ns=clocks,total=len(found),caps=[str(c) for _,c in found],
                          recovered=any(np.linalg.norm(x-np.sign(x@target)*target)<1e-7 for x,_ in found))
        out[name]=row
    (HERE/'rank-dense-line.json').write_text(json.dumps(out,indent=2)+'\n')
    print({k:sum(v[k]['recovered'] for v in out.values()) for k in ('native','rotated')})


if __name__=='__main__':
    main()
