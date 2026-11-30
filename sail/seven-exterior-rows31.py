"""Enumerate the red incidence masks possible at one point outside a red seven-side."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import argparse
import json


def vertices(mask):
    while mask:
        bit=mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def possibilities(adj,allowed,packing=True,order=31,small_set_cuts=True):
    n=len(adj); universe=(1<<n)-1; outside=order-1-n
    assert order in (31,33)
    through=(order-1)//2;cap=7 if order==31 else 8
    assert n in (14,16)
    blue=[universe ^ neighbors ^ (1<<x) for x,neighbors in enumerate(adj)]
    pairs=list(combinations(range(n),2))
    red_pairs=[(x,y) for x,y in pairs if adj[x]>>y&1 and y!=(x^1)]
    blue_pairs=[(x,y) for x,y in pairs if blue[x]>>y&1]
    # A six-set plus the exterior point has at most eighteen pairs of either color.
    # The analogous maximum on five plus the exterior point is fourteen.
    invalid=[False]*(1<<n)
    red_forbid=set();blue_forbid=set()
    for size,lim in (((5,14),(6,18)) if small_set_cuts else ()):
        for t in combinations(range(n),size):
            red=sum((adj[x]>>y)&1 for x,y in combinations(t,2))
            for count,store in ((red,red_forbid),(size*(size-1)//2-red,blue_forbid)):
                k=lim-count+1
                if k<=size:
                    for vs in combinations(t,max(k,0)):store.add(sum(1<<x for x in vs))
    for masks,flip in ((red_forbid,0),(blue_forbid,universe)):
        for sub in masks:
            rest=universe^sub; other=rest
            while True:
                invalid[(sub|other)^flip]=True
                if other==0:break
                other=(other-1)&rest
    min_degree=[next(i+5 for i in range(6) if a>>i&1) for a in allowed]
    max_degree=[max(i+5 for i in range(6) if a>>i&1) for a in allowed]
    def match(edges,needed=0):
        edges_by_vertex=[0]*n
        for x,y in edges:
            edges_by_vertex[x]|=1<<y;edges_by_vertex[y]|=1<<x
        @lru_cache(None)
        def visit(mask):
            if mask==0:return 0
            bit=mask&-mask;x=bit.bit_length()-1;rest=mask-bit
            best=visit(rest) if not (needed&bit) else -100
            for y in vertices(rest&edges_by_vertex[x]):best=max(best,1+visit(rest^(1<<y)))
            return best
        domain=needed
        for x,y in edges:domain |= (1<<x)|(1<<y)
        return visit(domain)
    out=[]
    for red in range(1<<n):
        if invalid[red]:continue
        nr=red.bit_count();other=universe^red
        R=[(x,y) for x,y in red_pairs if red>>x&1 and red>>y&1 and not adj[x]&adj[y]&red]
        B=[(x,y) for x,y in blue_pairs if other>>x&1 and other>>y&1 and not blue[x]&blue[y]&other]
        # If the assigned degree at x equals its red degree in A, every
        # red exterior incidence at x is covered by one of the red pairs R.
        must=sum(1<<x for x in vertices(red) if max_degree[x]==adj[x].bit_count())
        rm=match(R,must);bm=match(B)
        if rm<0:continue
        for d in range(5,11):
            w=outside-1-2*d+nr
            if not 1<=w<=min(cap,through-d):continue
            if not 0<=through-d-w<=bm:continue
            if any((adj[x]&red).bit_count()>min(cap,d,max_degree[x]) for x in vertices(red)):continue
            if any((blue[x]&other).bit_count()>min(cap,through-d,through-min_degree[x]) for x in vertices(other)):continue
            out.append((red,d,rm,bm,R,B))
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("input",type=Path)
    p.add_argument("out",type=Path);p.add_argument("--indices",nargs="+",type=int)
    z=p.parse_args();data=json.loads(z.input.read_text());result={}
    for i in z.indices or range(len(data["graphs"])):
        _,_,adj,allowed,ids=data["graphs"][i];rows=possibilities(adj,allowed)
        result[i]={d:dict(count=sum(e[1]==d for e in rows),
                          maxMatching=max([r[2] for r in rows if r[1]==d],default=-1)) for d in range(5,11)}
        print(i,result[i],flush=True);z.out.write_text(json.dumps(result)+"\n")
