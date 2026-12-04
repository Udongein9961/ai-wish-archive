"""Use integer affine eigenvalue labels. All accepted crossings use exact counts."""
import json
from fractions import Fraction as F
from time import perf_counter_ns
import numpy as np
import networkx as nx
from rank_equitable import graphs,pencil,HERE,SPAN
from rank_crossing import inertia,count_at


def labels(values):
    return sorted({int(round(x)) for x in values if abs(x-round(x))<1e-7})


def line_proofs(h,v):
    assert h.dtype==v.dtype==np.int64 and len(h)<=128 and max(abs(h).max(),abs(v).max())<100000
    d,u=np.linalg.eigh(h)
    slopes=labels(np.linalg.eigvalsh(v))
    entries=[np.linalg.eigvalsh(h+t*v) for t in (-SPAN,SPAN)]
    eye=np.eye(len(h),dtype=np.int64)
    proofs=[]
    for a in labels(d):
        q=u[:,abs(d-a)<1e-7]
        for b in slopes:
            ell=[a+t*b for t in (-SPAN,SPAN)]
            counts=[int(np.count_nonzero(x<e-1e-8)) for x,e in zip(entries,ell,strict=True)]
            if min(counts)>=10 or counts[0]==counts[1]:
                continue
            y=v-b*eye
            if np.linalg.svd(y@q,compute_uv=False)[-1]>1e-7:
                continue
            x=h-a*eye
            neg,m=inertia((x@x+y@y).tolist())
            assert neg==0
            if not m:
                continue
            ends=[count_at(x,y,F(t)) for t in (-SPAN,SPAN)]
            if not all(nzero==m for _,nzero in ends):
                continue
            low,high=sorted(nneg for nneg,_ in ends)
            # Require cuts that are separated at BOTH endpoints; for m>1 this
            # excludes cuts inside a persistent multiplet at either endpoint.
            for k in range(low+m,min(high,10)+1):
                if any(vals[k]-vals[k-1]<1e-9 for vals in entries):
                    continue
                proofs.append(dict(k=k,a=a,b=b,dimension=m,counts=ends))
    return proofs


def main():
    results={}
    old=json.loads((HERE/'rank-equitable.json').read_bytes())
    for name,g in graphs():
        w=nx.to_numpy_array(g,dtype=np.int64)
        rows=[]
        for j in range(len(g)):
            h,v=pencil(w,j)
            times=[]
            for _ in range(3):
                t0=perf_counter_ns()
                proofs=line_proofs(h,v)
                times.append(perf_counter_ns()-t0)
            rows.append(dict(proofs=proofs,ns=times))
        results[name]=rows
        print(name,sum(len({p['k'] for p in r['proofs']}) for r in rows),
              sum(len({p['k'] for p in r['proofs']}-set(o['ranks']['old'])) for r,o in zip(rows,old[name])),flush=True)
    (HERE/'rank-lines.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__=='__main__':
    main()
