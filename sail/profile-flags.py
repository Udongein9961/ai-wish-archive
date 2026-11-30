"""Conditional star and block-count identities on six-point induced flags."""
import argparse
from collections import defaultdict
from itertools import combinations
from math import comb,lcm,prod
import json
from pathlib import Path
import runpy

lib=runpy.run_path(str(Path(__file__).with_name("induced-flags.py")))
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,csr_matrix,diags,vstack
import numpy as np


def build(n):
    catalog=lib["Catalog"](6)
    patterns=list(catalog.patterns())
    root=lib["Catalog"](5)
    lookup,_=root.lookup(False)
    labels={}
    entries=[]
    def put(key,col,val):
        if val:entries.append((labels.setdefault(key,len(labels)),col,val))
    # Store rows as separate count and multiplicity matrices so profile parameters
    # can change without rebuilding the catalog.
    for s in range(6):
        root=lib["Catalog"](s)
        classmap={}
        for idx,(g,m,_,_) in enumerate(root.patterns()):
            for _,pe,pt in root.maps:
                classmap[lib["move"](g,pe),lib["move"](m,pt)]=idx
        vertex_lookup=root.lookup(True)[0] if s else {}
        samples=[]
        for R in combinations(range(6),s):
            pp=[catalog.pair_index[tuple(R[i] for i in e)] for e in root.pairs]
            pt=[catalog.triple_index[tuple(R[i] for i in e)] for e in root.triples]
            samples.append((R,sum(1<<x for x in R),pp,pt))
        den=lcm(*(comb(6-s,l) for l in range(7-s)))
        wt=[den*comb(n-s,l)//comb(6-s,l) for l in range(7-s)]
        for col,(g,m,used,_) in enumerate(patterns):
            neigh=[0]*6
            for e,(x,y) in enumerate(catalog.pairs):
                if g>>e&1:neigh[x]|=1<<y;neigh[y]|=1<<x
            triples=[(sum(1<<x for x in T),int(bool(g&catalog.edges[h]))) for h,T in enumerate(catalog.triples) if m>>h&1]
            for R,mask,pp,pt in samples:
                sub=(lib["projection"](g,pp),lib["projection"](m,pt))
                typ=classmap[sub]
                put(("mass",s,typ),col,den)
                j=5-s
                if j:
                    for c in (0,1):
                        total=0
                        for x in range(6):
                            neighbors=neigh[x] if c else 63^neigh[x]^(1<<x)
                            a=(neighbors&mask).bit_count()
                            b=(neighbors&~mask).bit_count()
                            total+=sum(comb(a,j-l)*comb(b,l)*wt[l+int(not(mask>>x&1))]
                                       for l in range(max(0,j-a),min(j,b)+1))
                        put(("star",s,typ,c),col,total)
                if s==3:
                    for B,c in triples: put(("block",s,typ,c),col,wt[(B&~mask).bit_count()])
                if s==0:
                    for ((x,c),(y,d)) in combinations(triples,2):
                        if not(x&y):put(("disjoint",c+d),col,wt[6])
                if s==5:
                    ext=next(i for i in range(6) if not(mask>>i&1))
                    for (x,y),key in zip(root.pairs,lookup[sub][0]):
                        if key is not None:
                            idx=catalog.triple_index[tuple(sorted((R[x],R[y],ext)))]
                            put(("completion",key),col,(n-5)*((m>>idx)&1)-1)
                if s:
                    D=6-s
                    for x,vkey in zip(R,vertex_lookup[sub][1]):
                        a=(neigh[x]&mask).bit_count()
                        b=(neigh[x]&~mask).bit_count()
                        for j in range(D+1):
                            count=sum(comb(a,j-l)*comb(b,l)*wt[l]
                                      for l in range(max(0,j-a),min(j,b)+1))
                            put(("point",s,vkey,j),col,count)
    a,b,v=zip(*entries)
    matrix=coo_matrix((v,(a,b)),shape=(len(labels),len(patterns)),dtype=np.int64).tocsr()
    return {key:matrix[i] for key,i in labels.items()},len(patterns)


def model(n,N,data,m):
    t=(n-1)//2
    red=sum(k*v for k,v in N.items())//3
    totals=[n*(n-1)//6-red,red]
    ds=sorted(2*i for i in N)
    d=len(ds)
    diff=[prod(z-degree for degree in ds) for z in range(d+1)]
    poly=[]
    while diff:
        poly.append(diff[0]);diff=[b-a for a,b in zip(diff,diff[1:])]
    zero=csr_matrix((1,m),dtype=np.int64); rows=[]
    for key,row in data.items():
        kind=key[0]
        if kind=="completion":rows.append(row)
        elif kind=="mass":
            _,s,typ=key;j=5-s
            if j:
                for c in (0,1):
                    W=sum(k*comb(2*(i if c else t-i),j) for i,k in N.items())
                    rows.append(data.get(("star",s,typ,c),zero)-W*row)
            if s==3:
                for c in (0,1):rows.append(data.get(("block",s,typ,c),zero)-totals[c]*row)
            if s==0:
                counts=[comb(totals[0],2)-sum(k*comb(t-i,2) for i,k in N.items()),
                        totals[0]*totals[1]-sum(k*i*(t-i) for i,k in N.items()),
                        comb(totals[1],2)-sum(k*comb(i,2) for i,k in N.items())]
                rows.extend(data.get(("disjoint",c),zero)-count*row for c,count in enumerate(counts))
        elif kind=="point" and key[1]==6-d and key[-1]==0:
            rows.append(sum((poly[j]*data.get((*key[:-1],j),zero) for j in range(d+1)),zero))
    return vstack(rows,format="csr")


def verify(A,y):
    assert len(y)==A.shape[0] and all(type(v) is int for v in y)
    C=A.tocsc()
    minimum=min(sum(y[int(i)]*int(v) for i,v in zip(C.indices[C.indptr[j]:C.indptr[j+1]],
                                                       C.data[C.indptr[j]:C.indptr[j+1]]))
                for j in range(C.shape[1]))
    assert minimum>0
    return minimum


def test(A):
    scale=np.maximum(1,A.max(axis=1).toarray().ravel())
    scale=np.maximum(scale,-A.min(axis=1).toarray().ravel())
    mat=diags(1/scale)@A
    m=A.shape[1]
    M=vstack([mat,csr_matrix(np.ones((1,m)))],format="csr")
    rhs=np.r_[np.zeros(mat.shape[0]),1.]
    res=linprog(np.zeros(m),A_eq=M,b_eq=rhs,method="highs",options={"time_limit":2.})
    if res.success:return None
    if res.status!=2:
        res=linprog(np.zeros(m),A_eq=M,b_eq=rhs,method="highs-ipm",options={"time_limit":8.})
        if res.success:return None
    # Strictly separate zero from the convex hull of the columns.
    dual=linprog(np.zeros(len(scale)),A_ub=-mat.T,b_ub=-np.ones(m),
                 bounds=(None,None),method="highs",options={"time_limit":10.})
    if not dual.success:
        print("undecided, retaining:",res.message,dual.message,flush=True)
        return None
    y=[round(10**12*z/s) for z,s in zip(dual.x,scale)]
    verify(A,y)
    return y


def control():
    # Exhaust all six-sets of an explicitly constructed colored affine plane.
    n=9
    def third(x,y):
        return (-x%3-y%3)%3+3*((-int(x//3)-int(y//3))%3)
    triples=[(x,y,third(x,y)) for x,y in combinations(range(n),2) if y<third(x,y)]
    owner={e:h for h,T in enumerate(triples) for e in combinations(T,2)}
    def edge(x,y):return owner[tuple(sorted((x,y)))]
    tops=[(h,[edge(x,y) for y in T]) for h,T in enumerate(triples) for x in range(n) if x not in T]
    for mask in range(1<<len(triples)):
        color=lambda h:(mask>>h)&1
        if all(any(color(e)!=color(h) for e in spokes) for h,spokes in tops):
            ds=[sum(color(h) for h,T in enumerate(triples) if x in T) for x in range(n)]
            if len(set(ds))>=2:break
    else:raise ValueError("control not found")
    N={i:ds.count(i) for i in set(ds)}
    child=lib["Catalog"](6)
    patterns={(g,m):i for i,(g,m,_,_) in enumerate(child.patterns())}
    counts=np.zeros(len(patterns),dtype=np.int64)
    for Y in combinations(range(n),6):
        g=sum(color(edge(Y[i],Y[j]))<<z for z,(i,j) in enumerate(child.pairs))
        m=sum(int(tuple(Y[x] for x in T) in triples)<<z for z,T in enumerate(child.triples))
        canon=min((lib["move"](g,pe),lib["move"](m,pt)) for _,pe,pt in child.maps)
        counts[patterns[canon]]+=1
    data,m=build(n)
    A=model(n,N,data,m)
    assert counts.sum()==comb(9,6) and not (A@counts).any()
    print("control red-line mask",mask,"profile",N,"exact zero residual on",A.shape[0],"rows")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("order",type=int,choices=(31,33))
    p.add_argument("--limit",type=int)
    p.add_argument("--out",type=Path)
    p.add_argument("--control",action="store_true",help="also check all rows on an order-nine host")
    p.add_argument("--replay",type=Path,help="verify stored separations by integer dot products")
    args=p.parse_args()
    n=args.order
    if args.control:control()
    data,m=build(n)
    assert m==728
    profiles=json.loads(Path(__file__).with_name(f"gram-profiles-{n}.json").read_text())["signedProfiles"]
    profiles=[{int(i):v for i,v in row.items()} for row in profiles]
    profiles.sort(key=lambda N:-sum(v*(2*i-(n-1)//2)**2 for i,v in N.items()))
    if args.replay:
        record=json.loads(args.replay.read_text())
        assert record["order"]==n
        def key(N):return tuple(sorted((int(i),v) for i,v in N.items()))
        keys=[key(N) for N in record["kept"]]+[key(N) for N,y in record["certificates"]]
        assert sorted(keys)==sorted(map(key,profiles))
        for N,y in record["certificates"]:
            verify(model(n,dict(key(N)),data,m),y)
        print("exactly verified",len(record["certificates"]),"excluded profiles")
        raise SystemExit(0)
    if args.limit:profiles=profiles[:args.limit]
    print("built",m,"patterns;",len(profiles),"profiles",flush=True)
    kept=[];certs=[]
    for k,N in enumerate(profiles):
        y=test(model(n,N,data,m))
        if y is None:kept.append(N)
        else:certs.append([N,y])
        if k==0 or (k+1)%40==0:print("processed",k+1,"excluded",len(certs),flush=True)
    print("tested",len(profiles),"survived",len(kept),"certified exclusions",len(certs),flush=True)
    if args.out:args.out.write_text(json.dumps({"order":n,"kept":kept,"certificates":certs},separators=(",",":"))+"\n")
