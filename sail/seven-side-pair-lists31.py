"""Bound external common neighbors of a pair by assigning mates to the opposite common neighborhood."""
import argparse
from itertools import combinations
import json
from pathlib import Path


def external_bounds(adj,opposite=False,stop_at_bad=False,only=None,order=31):
    n=len(adj);p=n;pts=range(n+1)
    assert order in (31,33)
    rows=[w|(1<<p) for w in adj]+[(1<<p)-1]
    color=lambda u,v:(rows[u]>>v)&1
    fixed={}
    for i in range(0,n,2):
        tri={p,i,i+1}
        for u,v in combinations(sorted(tri),2):fixed[u,v]=next(iter(tri-{u,v}))
    def known_block(t,c):
        tri=set(t)
        if any(color(u,v)!=c for u,v in combinations(t,2)):return False
        if any(fixed.get((u,v),next(iter(tri-{u,v}))) not in tri for u,v in combinations(sorted(t),2)):return False
        return not any(z not in tri and all(color(z,w)==c for w in t) for z in pts)
    results={}
    for a,b in combinations(range(n),2):
        if only is not None and (a,b)!=only:continue
        c=color(a,b)^int(opposite);opp=1-c
        common=[v for v in pts if v not in (a,b) and color(a,v)==color(b,v)==c]
        other=[v for v in pts if v not in (a,b) and color(a,v)==color(b,v)==opp]
        tasks=[e for e in combinations(other,2) if color(*e)==opp]
        labels=[a,b,*common]
        lists=[sum(1<<j for j,z in enumerate(labels) if known_block((*e,z),opp)) for e in tasks]
        conflict=[]
        for i,e in enumerate(tasks):
            neighbors=0
            for j,v in enumerate(tasks):
                if i==j:continue
                if (not set(e).isdisjoint(v) or any(all(color(x,y)==opp for y in v) for x in e)
                    or any(all(color(x,y)==opp for y in e) for x in v)):
                    neighbors|=1<<j
            conflict.append(neighbors)
        def ok(t):
            external=((1<<t)-1)<<len(labels)
            domain=[choices|(0 if tuple(e) in fixed else external) for choices,e in zip(lists,tasks)]
            def recurse(todo,used):
                if not todo:return True
                i=min((i for i in range(len(tasks)) if todo>>i&1),
                      key=lambda j:(domain[j].bit_count(),-(conflict[j]&todo).bit_count()))
                available=domain[i]
                unused=available&external&~used
                available=(available&~unused)|(unused&-unused)
                while available:
                    lit=available&-available;available^=lit
                    touched=[j for j in range(len(tasks)) if todo>>j&1 and conflict[i]>>j&1 and domain[j]&lit]
                    for j in touched:domain[j]^=lit
                    if recurse(todo^(1<<i),used|lit):return True
                    for j in touched:domain[j]|=lit
                return False
            return recurse((1<<len(tasks))-1,0)
        # Only an own-color pair has the global cap seven. For the other
        # color use the number of available exterior vertices at this stage.
        upper=(order-1-n) if opposite else (7 if order==31 else 8)-len(common)
        lower=next((t for t in range(upper+1) if ok(t)),upper+1)
        results[a,b]=(lower,upper)
        if stop_at_bad and lower>upper:break
    return results


if __name__=="__main__":
    pa=argparse.ArgumentParser(description=__doc__);pa.add_argument("source",type=Path)
    pa.add_argument("out",type=Path);pa.add_argument("--slice",nargs=2,type=int,default=(0,1))
    pa.add_argument("--opposite",action="store_true")
    z=pa.parse_args();data=json.loads(z.source.read_text());reps=data.get("graphs",data.get("representatives"))
    rows={}
    for i in range(z.slice[0],len(reps),z.slice[1]):
        bounds=external_bounds(reps[i][2],z.opposite);bad=[e for e,(lo,hi) in bounds.items() if lo>hi]
        rows[i]=dict(bad=bad,bounds=[(x,y,lo,hi) for (x,y),(lo,hi) in bounds.items() if lo])
        z.out.write_text(json.dumps(rows,separators=(",",":"))+"\n")
    print(len(rows),sum(bool(v["bad"]) for v in rows.values()),flush=True)
