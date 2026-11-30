"""One outside point and matching capacities at a fixed perfect eight-pair side."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
import os
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np

HERE=Path(__file__).resolve().parent
ALL=(1<<17)-1
POPC=np.array([i.bit_count() for i in range(1<<17)],dtype=np.int16)


def side(mask):
    G=[0]*17
    for u,v in combinations(range(17),2):
        if u==0: red=True
        else:
            a,j=divmod(u-1,2);b,k=divmod(v-1,2)
            red=a==b or (j^k)==(0 if not a else mask>>((a-1)*(14-a)//2+b-a-1)&1)
        if red:G[u]|=1<<v;G[v]|=1<<u
    return G


def census(mask,choices):
    G=side(mask);C=[ALL&~(v|1<<i) for i,v in enumerate(G)]
    alive=np.arange(0,1<<17,2,dtype=np.int32) # red signatures; bit zero is the root
    bounds=[]
    for k in [6,5,4,3]:
        for group in combinations(range(17),k):
            s=sum(1<<v for v in group)
            for color,adj in [(1,G),(0,C)]:
                edges=sum((s&adj[v]).bit_count() for v in group)//2
                if k==6:cap=18-edges
                elif k==5:cap=14-edges
                else:
                    if edges!=k*(k-1)//2:continue
                    common=ALL
                    for v in group:common&=adj[v]
                    if common.bit_count()<(2 if k==4 else 5):continue
                    cap=k-1
                if cap<k:bounds.append((cap,s,color))
    for cap,s,c in sorted(bounds):
        m=alive if c else ~alive
        alive=alive[POPC[m&s]<=cap]
    for u,v in combinations(range(17),2):
        red=bool(G[u]>>v&1);adj=G if red else C
        if (adj[u]&adj[v]).bit_count()>=8:
            s=(1<<u)|(1<<v);m=alive if red else ~alive
            alive=alive[(m&s)!=s]
    ds=[(8,8)]+[(min(degrees),max(degrees)) for _,degrees in choices for _ in (0,1)]
    for v in range(17):
        red_w=POPC[alive&G[v]];blue_w=POPC[(~alive)&C[v]]
        is_red=(alive>>v&1)>0
        alive=alive[np.where(is_red,red_w<=min(8,ds[v][1]),blue_w<=min(8,16-ds[v][0]))]
    types={}
    edges=[(u,v) for u,v in combinations(range(1,17),2) if (u-1)//2!=(v-1)//2 and G[u]>>v&1]
    assert len(edges)==56
    for signature in alive.tolist():
        eligible=[(u,v) for u,v in edges if (1<<u|1<<v)&signature==(1<<u|1<<v) and not signature&G[u]&G[v]]
        H=[0]*17
        for u,v in eligible:H[u]|=1<<v;H[v]|=1<<u
        @lru_cache(None)
        def matching(s):
            if not s:return 0
            x=s&-s;i=x.bit_length()-1
            left=s^x;best=matching(left);options=H[i]&left
            while options:
                y=options&-options;options^=y
                best=max(best,1+matching(left^y))
            return best
        types[signature]=(matching(signature),eligible)
    return types


if __name__=='__main__':
    data=json.loads((HERE/'maximum-eight-perfect-side.json').read_text())['signatures']
    for m,choices in data.items():
        if 2*sum(min(ds)==10 for _,ds in choices)>4:continue
        types=census(int(m),choices);print(m,len(types),Counter(k for k,e in types.values()),flush=True)
