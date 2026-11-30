"""Hereditary projections of ordinary common-neighbor graphs for every own codegree up to seven."""
import argparse
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,permutations
import gzip
import json
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent
DEGREES=list(combinations_with_replacement(range(5,11),2))


def word(g,p):
    return sum(((g[p[i]]>>p[j])&1)<<(i*(i-1)//2+j) for i in range(len(p)) for j in range(i))


@lru_cache(None)
def labels(g):
    return {word(g,p) for p in permutations(range(len(g)))}


def build():
    edge=runpy.run_path(str(HERE/"diamond-maxedge31.py"))
    frontier=json.loads((HERE/"maximum-seven-final-cover-seed.json").read_text())
    table=[[]]
    for w in range(1,8):
        k=w-1;levels=[[0]*(1<<(j*(j-1)//2)) for j in range(k+1)]
        for j,(a,b) in enumerate(DEGREES):
            if w>a:continue
            graphs=edge["shapes"](a,b,w)
            if w==7 and a==7 and b in (7,8):
                index=frontier[f"7/7,{b}"];assert len(graphs)==index["total"]
                graphs=[graphs[t] for t in index["pending"]]
            for g in graphs:
                for m in labels(tuple(g)):levels[-1][m]|=1<<j
        for j in reversed(range(k)):
            mask=len(levels[j])-1
            for m,t in enumerate(levels[j+1]):levels[j][m&mask]|=t
        table.append(levels)
    return table


def available(adj,red,table):
    n=len(adj);p=n;v=n+1;N=n+1+(red is not None);U=(1<<N)-1
    redg=[a|(1<<p) for a in adj]+[(1<<n)-1]
    if red is not None:
        for x in range(n):redg[x]|=(((red>>x)&1)<<v)
        redg.append(red)
    gs=[[U^(1<<x)^a for x,a in enumerate(redg)],redg]
    fixed={}
    for x in range(0,n,2):
        t=(x,x+1,p)
        for i in range(3):fixed[tuple(sorted((t[i-2],t[i-1])))]=t[i]
    result=[]
    for x,y in combinations(range(N),2):
        c=(redg[x]>>y)&1;g=gs[c];mask=g[x]&g[y]
        common=[z for z in range(N) if mask>>z&1]
        k=len(common);mate=fixed.get((x,y))
        m=word(g,common) if k<=6 else None
        smaller=set()
        for z in common:
            if mate is not None and z!=mate:continue
            if mask&g[z]:continue
            if fixed.get(tuple(sorted((x,z))),y)!=y or fixed.get(tuple(sorted((y,z))),x)!=x:continue
            smaller.add(word(g,[u for u in common if u!=z]))
        options=[0]*8
        for w in range(max(k,1),8):
            bits=0;levels=table[w]
            if w>k and mate is None:bits=levels[k][m]
            if k:
                for s in smaller:bits|=levels[k-1][s]
            options[w]=bits
        result.append((x,y,c,options,(gs[1-c][x]&gs[1-c][y]).bit_count(),k))
    return result


def degree_domains(edges,ds,red,d,base_bounds,external):
    n=len(ds);p=n;v=n+1;ds=list(ds)+[1<<(n//2-5)]+([] if red is None else [1<<(d-5)])
    relations=[]
    for x,y,c,options,known_opp,k in edges:
        if y==v and x<n:own,opp=external[x]
        elif y<n:own,opp=base_bounds.get((x,y),(0,0))
        else:own,opp=0,0
        opp=max(opp,known_opp)
        r=[0]*6
        for i in range(6):
            if not ds[x]>>i&1:continue
            for j in range(6):
                if not ds[y]>>j&1:continue
                a=5+i if c else 10-i;b=5+j if c else 10-j
                bit=1<<DEGREES.index(tuple(sorted((a,b))))
                lo=max(1,own,opp-31+2*(a+b));hi=min(7,a,b)
                if x==p and y==v:
                    w=29-n-2*d+red.bit_count();lo=max(lo,w);hi=min(hi,w)
                if y==p:lo=max(lo,k);hi=min(hi,k)
                if any(options[w]&bit for w in range(lo,hi+1)):r[i]|=1<<j
        if not any(r):return [0]*n
        relations.append((x,y,r))
    while True:
        before=ds[:]
        for x,y,r in relations:
            a=b=0
            for i,t in enumerate(r):
                if ds[x]>>i&1 and t&ds[y]:a|=1<<i;b|=t&ds[y]
            ds[x]=a;ds[y]=b
            if not a or not b:return [0]*n
        if ds==before:return ds[:n]


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("out",type=Path)
    z=p.parse_args();tables=build()
    with gzip.open(z.out,"wt",encoding="ascii") as dest:json.dump(tables,dest,separators=(",",":"))
    print([sum(bool(x) for x in levels[-1]) for levels in tables[1:]])
