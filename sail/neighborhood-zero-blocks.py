"""Exact maximum edge-disjoint eligible triangles in the forced opposite-color graph."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import argparse,json


def triangles(size,mask):
    fixed={};now=0
    for i,j in combinations(range(size),2):
        which=0 if i==0 else (mask>>now)&1
        if i:now+=1
        for p in (0,1):
            x,y=2*i+p,2*j+(p^which^1)
            fixed[x,y]=1<<len(fixed)
    result=[]
    for t in combinations(range(2*size),3):
        es=list(combinations(t,2))
        if all(e in fixed for e in es) and not any(all(tuple(sorted((x,v))) in fixed for v in t)
                for x in range(2*size) if x not in t):
            result.append(sum(fixed[e] for e in es))
    return result


def optimum(items):
    # A packing is a clique in the compatibility graph. Each independent
    # color class below contributes at most one vertex to a clique.
    edges=[sum(1<<j for j,y in enumerate(items) if not x&y) for x in items]
    best=0
    def expand(P,chosen):
        nonlocal best
        best=max(best,chosen)
        order=[];limits=[];rest=P;colors=0
        while rest:
            colors+=1;q=rest
            while q:
                v=q&-q;k=v.bit_length()-1
                order.append(k);limits.append(colors)
                rest^=v;q&=~(v|edges[k])
        for k,bound in zip(reversed(order),reversed(limits)):
            if chosen+bound<=best:return
            expand(P&edges[k],chosen+1);P^=1<<k
    expand((1<<len(items))-1,0)
    return best


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("orbits",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args();book=json.loads(a.orbits.read_text());result={}
    for size,rows in book.items():
        counts={m:optimum(triangles(int(size),m)) for m,k in rows}
        result[size]=counts
        print(size,sorted(Counter(counts.values()).items()),flush=True)
    if a.out:a.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
