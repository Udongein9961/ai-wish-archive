"""Enumerate the ordinary same-color common-neighbor graphs of an order-33 pair."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import argparse
import json
import runpy

HERE=Path(__file__).resolve().parent
old=runpy.run_path(str(HERE/'edge-common-spectrum.py'))
bits=old['vertices']


def forest(graph,mask):
    if mask.bit_count()>5:return False
    for four in combinations(bits(mask),4):
        if not any(graph[x]>>y&1 for x,y in combinations(four,2)):return False
    todo=mask
    while todo:
        start=todo&-todo;found=start;front=start;degree=0
        while front:
            bit=front&-front;front-=bit
            nbr=graph[bit.bit_length()-1]&mask
            degree+=nbr.bit_count()
            front|=nbr&~found;found|=nbr
        if degree>=2*found.bit_count():return False
        todo&=~found
    return True


def valid(graph):
    n=len(graph);full=(1<<n)-1
    opp=tuple(full^(1<<i)^v for i,v in enumerate(graph))
    if any(not forest(graph,x) for x in graph):return False
    if any(not forest(opp,opp[x]&opp[y]) for x,y in combinations(range(n),2) if opp[x]>>y&1):return False
    for k,lo,hi in ((5,1,7),(6,3,12),(7,3,18)):
        for pts in combinations(range(n),k):
            size=sum(graph[x]>>y&1 for x,y in combinations(pts,2))
            if not lo<=size<=hi:return False
    return True


def generate(graph_records=None):
    layer={()};result=[]
    for n in range(9):
        stats=Counter()
        for graph in sorted(layer):
            edges=sum(r.bit_count() for r in graph)//2
            triangles=sum((graph[x]&graph[y]).bit_count() for x,y in combinations(range(n),2) if graph[x]>>y&1)//3
            if old['matching_cover'](graph,30-3*n):
                stats[edges,triangles]+=1
                if graph_records is not None and n>=7:
                    graph_records.append([list(graph),edges,triangles])
        ratio=max((Fraction(t,e) for e,t in stats if e),default=Fraction(0,1))
        print(n,len(layer),sum(stats.values()),str(ratio),max((t for e,t in stats),default=0),flush=True)
        result.append({'points':n,'before_mate_coloring':len(layer),'ratio':str(ratio),
                       'counts':{f'{e},{t}':c for (e,t),c in sorted(stats.items())}})
        if n==8:break
        nxt=set()
        for g in layer:
            for nbr in range(1<<n):
                if nbr.bit_count()>5:continue
                h=tuple(row|((nbr>>v&1)<<n) for v,row in enumerate(g))+(nbr,)
                if valid(h):nxt.add(old['canonical'](h))
        layer=nxt
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('receipt',type=Path)
    p.add_argument('--replay',action='store_true');p.add_argument('--graphs',type=Path)
    a=p.parse_args();graphs=[];data=generate(graphs if a.graphs else None)
    if a.replay:assert data==json.loads(a.receipt.read_text())
    else:a.receipt.write_text(json.dumps(data,separators=(',',':'))+'\n')
    if a.graphs:
        if a.replay:assert graphs==json.loads(a.graphs.read_text())
        else:a.graphs.write_text(json.dumps(graphs,separators=(',',':'))+'\n')
