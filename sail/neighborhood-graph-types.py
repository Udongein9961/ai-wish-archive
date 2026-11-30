"""Quotient fully specified neighborhood graphs by pair permutations and endpoint flips."""
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
import argparse,json,runpy

HERE=Path(__file__).parent
two=runpy.run_path(str(HERE/"two-neighborhoods.py"))


def graph(mask,removed,size=8):
    deleted=set(map(tuple,removed));adj=[0]*(2*size)
    for x,y in combinations(range(2*size),2):
        if (x,y) in deleted:continue
        if x//2==y//2 or (x%2)^(y%2)==int(bool(mask&two["signed_pairs"](size).get((x//2,y//2),0))):
            adj[x]|=1<<y;adj[y]|=1<<x
    return adj


def profiles(g):
    def vertex(x):
        return (g[x].bit_count(),tuple(sorted((g[x]&g[y]).bit_count() for y in range(len(g)) if g[x]>>y&1)))
    return [tuple(sorted((vertex(i),vertex(i+1)))) for i in range(0,len(g),2)]


def equivalent(g,h):
    p,q=profiles(g),profiles(h)
    if sorted(p)!=sorted(q):return False
    order=sorted(range(len(p)),key=lambda i:p.count(p[i]))
    matches=[]
    def assign(k,used):
        if k==len(p):return True
        i=order[k]
        for j in range(len(p)):
            if used>>j&1 or p[i]!=q[j]:continue
            for flip in (0,1):
                pairs=[(2*i+s,2*j+(s^flip)) for s in (0,1)]
                if all(((g[x]>>u)^(h[y]>>v))&1==0 for x,y in pairs for u,v in matches):
                    matches.extend(pairs)
                    if assign(k+1,used|1<<j):return True
                    del matches[-2:]
        return False
    return assign(0,0)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("tables",type=Path,nargs="+");ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--size",type=int,default=8)
    a=ap.parse_args();classes=defaultdict(list);out=defaultdict(list);cover={}
    for table in a.tables:
        rows=json.loads(table.read_text());subset=[]
        assert all(r["complete"] for r in rows.values())
        for m,r in rows.items():
            for z in r["deletions"]:
                adj=graph(int(m),z,a.size);key=len(z),tuple(sorted(profiles(adj)))
                entry=next((i for i,g in classes[key] if equivalent(adj,g)),None)
                if entry is None:
                    entry=len(out[len(z)]);classes[key].append((entry,adj));out[len(z)].append([int(m),z])
                subset.append(entry)
        cover[table.name]=subset
    print({k:len(v) for k,v in sorted(out.items())},flush=True)
    a.out.write_text(json.dumps({"types":out,"cover":cover},separators=(",",":"))+"\n")
