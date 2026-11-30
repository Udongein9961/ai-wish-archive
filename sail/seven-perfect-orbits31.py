"""Quotient the surviving marked sixteen-vertex graphs by explicit signed pair permutations."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent
local=runpy.run_path(str(HERE/"seven-perfect-strong31.py"))


def graph(template,deleted,near=False):
    signs=local["core"]["native"]["signed_pairs"](8)
    adj=[1<<(u^1) for u in range(16)]
    pos=0
    for u in range(16):
        i,k=divmod(u,2)
        for j in range(i+1,8):
            flip=bool(template&signs.get((i,j),0))
            v=2*j+(k^flip)
            if not deleted>>pos&1:
                adj[u]|=1<<v;adj[v]|=1<<u
            pos+=1
    if near:assert sum(row.bit_count() for row in adj)==110 and all(5<=row.bit_count()<=7 for row in adj)
    else:assert all(row.bit_count()==7 for row in adj)
    assert pos==56
    return adj


def colors(adj):
    # Vertex features are used only to prune explicit isomorphism searches.
    points=range(len(adj))
    return [(sum((adj[u]&adj[v]).bit_count() for v in points if adj[u]>>v&1),
             tuple(sorted((adj[u]&adj[v]).bit_count() for v in points if adj[u]>>v&1)))
            for u in points]


def isomorphism(a,b,ca,cb):
    n=len(a)
    options=[[v for v in range(n) if ca[u]==cb[v] and ca[u^1]==cb[v^1]] for u in range(0,n,2)]
    order=sorted(range(n//2),key=lambda i:len(options[i]))
    rel={}
    def assign(j,used):
        if j==n//2:return [rel[i] for i in range(n)]
        x=2*order[j]
        for v in options[x//2]:
            if used>>(v//2)&1:continue
            if any((a[x+t]>>u&1)!=(b[v^t]>>w&1) for u,w in rel.items() for t in (0,1)):continue
            rel[x]=v;rel[x+1]=v^1
            hit=assign(j+1,used|1<<(v//2))
            if hit is not None:return hit
            del rel[x];del rel[x+1]
        return None
    return assign(0,0)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out",type=Path);cli.add_argument("inputs",type=Path,nargs="+")
    cli.add_argument("--partial",action="store_true")
    cli.add_argument("--target-size",type=int,default=8)
    z=cli.parse_args()
    masks=json.loads((HERE/"neighborhood-orbits-31.json").read_text())["8"]
    seen=set();buckets={};reps=[];members={}
    for path in z.inputs:
        for k,(_,_,rows) in json.loads(path.read_text()).items():
            i=int(k);assert i not in seen;seen.add(i)
            if z.target_size==8:assert rows["20"][0]==rows["26"][0]==0
            count,ds,_=rows[str(z.target_size)];assert len(ds)==count
            for deleted in ds:
                a=graph(masks[i][0],deleted);ca=colors(a)
                bucket=buckets.setdefault(tuple(sorted(ca)),[])
                for ident in bucket:
                    b=reps[ident][2];perm=isomorphism(a,b,ca,colors(b))
                    if perm is not None:break
                else:
                    ident=len(reps);reps.append([i,deleted,a]);bucket.append(ident);perm=list(range(16))
                assert sorted(perm)==list(range(16))
                assert all(perm[x^1]==(perm[x]^1) for x in range(16))
                assert all((a[x]>>y&1)==(reps[ident][2][perm[x]]>>perm[y]&1) for x,y in combinations(range(16),2))
                members[f"{i}/{deleted}"]=[ident,perm]
    assert z.partial or seen==set(range(243))
    z.out.write_text(json.dumps(dict(templates=sorted(seen),representatives=reps,members=members),separators=(",",":"))+"\n")
    print(len(members),len(reps),Counter(r[0] for r in members.values()),flush=True)
