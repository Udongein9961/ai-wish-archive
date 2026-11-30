"""Exact degree/codegree hulls conditional on an ordered edge in a fully marked five-set."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from math import gcd
import numpy as np
from scipy.spatial import ConvexHull
from scipy.sparse import coo_matrix


@lru_cache(None)
def hull(points):
    if not points:return ()
    a=np.asarray(points,dtype=np.int64);delta=a-a[0]
    dim=int(np.linalg.matrix_rank(delta))
    normals=set()
    def insert(v):
        n=tuple(int(x) for x in v);g=gcd(*n)
        if g:normals.add(tuple(x//g for x in n))
    def both(v):
        insert(v);insert(-v)
    axes=np.eye(3,dtype=np.int64)
    if not dim:
        for e in axes:both(e)
    elif dim==1:
        v=next(v for v in delta if np.any(v))
        z=next(np.cross(v,e) for e in axes if np.any(np.cross(v,e)))
        for axis in (v,z,np.cross(v,z)):both(axis)
    else:
        if dim==3:
            for i,j,k in ConvexHull(a).simplices:
                v=np.cross(a[j]-a[i],a[k]-a[i])
                insert(v if np.all((a-a[i])@v<=0) else -v)
        else:
            d=next(v for v in delta if np.any(v))
            plane=next(np.cross(d,v) for v in delta if np.any(np.cross(d,v)))
            both(plane)
            keep=[i for i in range(3) if i!=next(j for j,v in enumerate(plane) if v)]
            for i,j in ConvexHull(a[:,keep]).simplices:
                v=np.cross(a[j]-a[i],plane)
                insert(v if np.all((a-a[i])@v<=0) else -v)
    # Taking the actual support value keeps each inequality valid even if
    # floating-point hull discovery returns a redundant face.
    return tuple((v,max(sum(i*j for i,j in zip(v,p)) for p in points)) for v in sorted(normals))


def build(n,N,lib,diagrams,word,paired_ways,child_count,columns):
    cat=lib["Catalog"](6);five=lib["Catalog"](5);ext=n-5
    pmap={p:perm for p,pe,pt in five.maps for perm in [(pe,pt)] if p[:2]==(0,1)}
    @lru_cache(None)
    def oriented(g,m):
        return min((lib["move"](g,pe),lib["move"](m,pt)) for pe,pt in pmap.values())
    @lru_cache(None)
    def induced(a,b,w,k):
        return {sum((g[v]>>u&1) for u,v in combinations(t,2))
                for g in diagrams(n,min(a,b),max(a,b),w) for t in combinations(range(w-1),k)}
    @lru_cache(None)
    def conditions(g,m):
        c=g&1
        adj=[0]*5
        for j,(x,y) in enumerate(five.pairs):
            if (g>>j&1)==c:adj[x]|=1<<y;adj[y]|=1<<x
        bs={}
        for j,t in enumerate(five.triples):
            if m>>j&1:
                for i,z in enumerate(t):bs[tuple(sorted((t[i-1],t[i-2])))]=z
        mate=bs.get((0,1))
        K=[v for v in range(2,5) if v!=mate and adj[0]&adj[1]&(1<<v)]
        q0=[v for v in range(2,5) if adj[0]&(1<<v) and not adj[1]&(1<<v)]
        q1=[v for v in range(2,5) if adj[1]&(1<<v) and not adj[0]&(1<<v)]
        k=len(K);edges=sum((adj[x]>>y)&1 for x,y in combinations(K,2))
        typ=[]
        for x,q in enumerate((q0,q1)):
            marks=sum(bs.get((x,z)) in q for z in K)
            extra=sum(bs.get((x,z)) in q for z in q)//2
            typ.append((len(q)-marks,extra))
        opp=3-int(mate is not None)-k-len(q0)-len(q1)
        pts=set()
        for i,ni in N.items():
            for j,nj in N.items():
                if i==j and ni==1:continue
                a,b=(i,j) if c else ((n-1)//2-i,(n-1)//2-j)
                for w in range(k+1,min(a,b,7 if n==31 else 8)+1):
                    if n-2*(a+b)+w<opp:continue
                    if not all(paired_ways(w-1-k,d-w,t,f) for d,(t,f) in zip((a,b),typ)):continue
                    if edges not in induced(a,b,w,k):continue
                    pts.add((2*a,2*b,w))
        return hull(tuple(sorted(pts))) if pts else (((0,0,0),-1),)
    masks={}
    for z in range(6):
        for x in range(6):
            if x==z:continue
            for y in range(6):
                if y in (x,z):continue
                order=(x,y,*[v for v in range(6) if v not in (x,y,z)])
                masks[z,x,y]=([cat.pair_index[tuple(sorted(order[i] for i in e))] for e in five.pairs],
                              [cat.triple_index[tuple(sorted(order[i] for i in t))] for t in five.triples])
    ri=[];ci=[];vs=[];names={};col=0
    for g,m,_,_ in cat.patterns():
        if g in (0,32767):continue
        adj=[0]*6
        for j,(x,y) in enumerate(cat.pairs):
            if g>>j&1:adj[x]|=1<<y;adj[y]|=1<<x
        count=defaultdict(lambda:[0,0,0,0])
        for (z,x,y),(pe,pt) in masks.items():
            typ=oriented(lib["projection"](g,pe),lib["projection"](m,pt))
            red=typ[0]&1;rx,ry=(adj[x],adj[y]) if red else (63^(1<<x)^adj[x],63^(1<<y)^adj[y])
            acc=count[typ];acc[0]+=1
            for i,s in enumerate((rx,ry,rx&ry),1):acc[i]+=s.bit_count()+(ext-1)*((s>>z)&1)
        for typ,(freq,*vals) in count.items():
            for normal,cap in conditions(*typ):
                value=sum(u*v for u,v in zip(normal,vals))-cap*freq
                if value:
                    ri.append(names.setdefault((typ,normal,cap),len(names)));ci.append(col);vs.append(value)
        col+=1
    assert col==child_count
    return coo_matrix((vs,(ri,ci)),shape=(len(names),columns),dtype=np.int64).tocsr()
