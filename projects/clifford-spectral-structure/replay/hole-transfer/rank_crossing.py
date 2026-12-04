"""Exact crossing witnesses from common antisymmetric twin modes on empirical graphs."""
from fractions import Fraction as F
from time import perf_counter_ns
import json
import networkx as nx
import numpy as np
from projector_bench import HERE
from projector_response import SPAN
from rank_screen import operators


def inertia(a):
    """Exact symmetric elimination. A zero diagonal can be repaired by congruence."""
    a=[[F(x) for x in row] for row in a]
    neg=0
    while a:
        n=len(a)
        k=next((i for i in range(n) if a[i][i]),None)
        if k is None:
            pair=next(((i,j) for i in range(n) for j in range(i) if a[i][j]),None)
            if pair is None:
                return neg,n
            k,j=pair
            # Replace basis vector e_k by e_k+e_j, update row then column.
            a[k]=[x+y for x,y in zip(a[k],a[j],strict=True)]
            for row in a:
                row[k]+=row[j]
        a[0],a[k]=a[k],a[0]
        for row in a:
            row[0],row[k]=row[k],row[0]
        pivot=a[0][0]
        neg+=int(pivot<0)
        for i in range(1,n):
            if a[i][0]:
                ratio=a[i][0]/pivot
                for j in range(i,n):
                    a[i][j]-=ratio*a[0][j]
                    a[j][i]=a[i][j]
        a=[r[1:] for r in a[1:]]
    return neg,0


def twins(h,v):
    # Input graph Laplacians and slopes are small integers; these pair tests are exact.
    assert all(np.array_equal(a,np.rint(a)) and abs(a).max()<2**30 for a in (h,v))
    n=len(h)
    identity=np.eye(n,dtype=np.int64)
    for i in range(n):
        for j in range(i):
            z=identity[i]-identity[j]
            e,s=int(h[i,i]-h[i,j]),int(v[i,i]-v[i,j])
            if np.array_equal(h[:,i]-h[:,j],e*z) and np.array_equal(v[:,i]-v[:,j],s*z):
                basis=identity.copy()
                basis[:,i]+=basis[:,j]
                basis=np.delete(basis,j,axis=1)
                # Columns span the exact orthogonal complement of z. No normalization needed.
                yield (i,j,e,s),*[basis.T@(a.astype(np.int64)-b*identity)@basis for a,b in ((h,e),(v,s))]


def count_at(h,v,t):
    # Convert to Python integers before scaling by a possibly 64-bit dyadic denominator.
    return inertia(h.astype(object)*t.denominator+v.astype(object)*t.numerator)


def crossing_proofs(h,v,localize=False):
    records=[]
    width=F(SPAN)
    for mode,a,b in twins(h,v):
        first,last=count_at(a,b,-width),count_at(a,b,width)
        if first[1] or last[1]:
            continue
        for k in range(max(1,min(first[0],last[0])+1),min(10,max(first[0],last[0]))+1):
            l,r=-width,width
            left,right=first,last
            if localize:
                for _ in range(42):
                    mid=(l+r)/2
                    m=count_at(a,b,mid)
                    if m[0]<k<=m[0]+m[1]:
                        l=r=mid
                        left=right=m
                        break
                    if (m[0]<k)==(left[0]<k):
                        l,left=mid,m
                    else:
                        r,right=mid,m
            records.append(dict(mode=mode,k=k,ends=[first,last],bracket=[str(l),str(r)],
                                endpointCounts=[left,right]))
    return records


def main():
    assert inertia([[0,1],[1,0]])==(1,0) and inertia([[0,0],[0,0]])==(0,2)
    results={}
    for name,h,original,_ in operators('graphs'):
        graph=getattr(nx,name)()
        w=nx.to_numpy_array(graph)
        hub=int(np.argmax(w.sum(axis=1)))
        rows=[]
        for j in range(len(h)):
            part=np.zeros_like(w)
            part[j]=w[j]
            part[:,j]=w[:,j]
            v=250*(np.diag(part.sum(axis=1))-part)
            if j==hub:
                assert np.array_equal(v,original)
            t0=perf_counter_ns()
            proofs=crossing_proofs(h,v)
            duration=perf_counter_ns()-t0
            for rec in proofs:
                k=rec['k']
                # Numerical endpoint check independent of the exact complement reduction.
                for sign,end in zip((-1,1),rec['ends'],strict=True):
                    t=sign*SPAN
                    d=np.linalg.eigvalsh(h+t*v)
                    level=rec['mode'][2]+t*rec['mode'][3]
                    assert abs(d[end[0]]-level)<1e-10
            rows.append(dict(vertex=str(list(graph)[j]),proofs=proofs,ns=duration))
        targeted=crossing_proofs(h,original,localize=True)
        results[name]=dict(hub=hub,rows=rows,localized=targeted)
        print(name,len(rows),sum(bool(x['proofs']) for x in rows),targeted,flush=True)
    (HERE/'rank-crossings.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__=='__main__':
    main()
