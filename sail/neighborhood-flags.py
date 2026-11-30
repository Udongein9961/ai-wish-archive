"""Glue a certified near neighborhood to the unknown complementary neighborhood in six-point sampling."""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations,permutations
from math import comb
from pathlib import Path
import json,runpy

HERE=Path(__file__).parent


@lru_cache(None)
def transforms(k):
    edges=list(combinations(range(k),2))
    return [tuple(edges.index(tuple(sorted((p[i],p[j])))) for i,j in edges) for p in permutations(range(k))]


@lru_cache(None)
def canon(k,g,m):
    def move(v,map_):return sum(((v>>s)&1)<<i for i,s in enumerate(map_))
    return (k,*min((move(g,p),move(m,p)) for p in transforms(k)))


def extract(vertices,edge,mark):
    edges=list(combinations(vertices,2))
    return canon(len(vertices),sum(int(edge(i,j))<<h for h,(i,j) in enumerate(edges)),
                 sum(int(mark(i,j))<<h for h,(i,j) in enumerate(edges)))


def distribution(vertices,edge,mark,size):
    return Counter(extract(s,edge,mark) for s in combinations(vertices,size))


def extend(child,patterns,mapping,M,rhs,upper,mats,path):
    import numpy as np
    from scipy.sparse import coo_matrix,hstack,vstack
    graph=runpy.run_path(str(HERE/"neighborhood-graph-types.py"))["graph"]
    book=json.loads(Path(path).read_text())["types"]
    nears=[]
    for d,entries in book.items():
        for mask,deletions in entries:
            adj=graph(mask,deletions)
            nears.append((int(d),[distribution(range(16),lambda x,y:adj[x]>>y&1,lambda x,y:x//2==y//2,k)
                                  for k in range(6)]))
    observation=[];far_five=set()
    for g,m in patterns:
        col=Counter()
        for root in range(6):
            def color(x,y):return g>>child.pair_index[tuple(sorted((x,y)))]&1
            def matched(x,y):return m>>child.triple_index[tuple(sorted((root,x,y)))]&1
            parts=[]
            for c in (0,1):
                side=tuple(x for x in range(6) if x!=root and color(root,x)==c)
                parts.append(extract(side,lambda x,y:color(x,y)==c,matched))
            flag=tuple(sorted(parts,reverse=True));col[flag]+=1
            if flag[0][0]==5:far_five.add(flag[0])
        observation.append(col)
    def far_distribution(h):
        k,g,m=h;index={e:i for i,e in enumerate(combinations(range(k),2))};res=[]
        for size in range(6):
            rows=distribution(range(5),lambda x,y:g>>index[x,y]&1,lambda x,y:m>>index[x,y]&1,size)
            out={key:count*comb(16,size)//comb(5,size) for key,count in rows.items()}
            assert sum(out.values())==comb(16,size)
            res.append(out)
        return res
    far={h:far_distribution(h) for h in sorted(far_five)}
    keys={};ii=[];jj=[];vv=[];ri=[];rj=[];rv=[]
    def put(key,j,v,ls,cs,vs):
        if v:ls.append(keys.setdefault(key,len(keys)));cs.append(j);vs.append(v)
    for j,col in enumerate(observation):
        for key,count in col.items():put(key,j,comb(33,6)*count,ii,jj,vv)
    latent=0
    for row,(d,near) in enumerate(nears):
        for h,other in far.items():
            col=Counter()
            for k in range(6):
                for a,x in near[k].items():
                    for b,y in other[5-k].items():
                        col[tuple(sorted((a,b),reverse=True))]+=x*y
            assert sum(col.values())==comb(32,5)
            for flag,count in col.items():put(flag,latent,-66*count,ri,rj,rv)
            put(("edge-count",row),latent,12*h[1].bit_count()-(48+d),ri,rj,rv)
            put(("matching-count",row),latent,12*h[2].bit_count()-8,ri,rj,rv)
            latent+=1
    left=coo_matrix((vv,(ii,jj)),shape=(len(keys),len(patterns)),dtype=np.int64).tocsr()@mapping
    right=coo_matrix((rv,(ri,rj)),shape=(len(keys),latent),dtype=np.int64).tocsr()
    def pad(x):return hstack([x,coo_matrix((x.shape[0],latent),dtype=np.int64)],format="csr")
    M=vstack([pad(M),hstack([left,right])],format="csc")
    rhs=np.r_[rhs,np.zeros(len(keys))]
    print("near neighborhoods",len(nears),"far sample types",len(far),"gluing rows",len(keys),flush=True)
    return M,rhs,pad(upper) if upper is not None else None,[(s,pad(v)) for s,v in mats]
