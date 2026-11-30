"""Independent labeled hidden-row enumeration, proof-index coverage, and optional RUP replay."""
import argparse
import gzip
import json
import runpy
from itertools import combinations,groupby
from pathlib import Path
HERE=Path(__file__).resolve().parent
source=runpy.run_path(str(HERE/"six-eight-views.py"))

def labeled(ms,ds):
    positions=range(12)
    visible=[{x for x,m in enumerate(ms) if m>>k&1} for k in range(5)]
    groups=[list(t) for _,t in groupby(positions,key=lambda x:ms[x])]
    answer=set()
    for subset in combinations(positions,2*ds[-1]-10):
        rows=visible+[set(subset)]
        # Only intersections involving the newly added row can tighten here.
        if any(len(rows[k]&rows[-1])>min(ds[k],ds[-1])-5 for k in range(5)):continue
        if any(len(set.intersection(rows[-1],*(rows[k] for k in chosen)))>4-len(chosen)
               for width in (2,3,4) for chosen in combinations(range(5),width)):continue
        signatures=[frozenset(k for k,r in enumerate(rows) if x in r) for x in positions]
        if any(sum(len(s|other)==6 for other in signatures)<3 for s in signatures if len(s)==4):continue
        def paired(todo,k):
            if not todo:return True
            x=min(todo)
            return any(signatures[x]&signatures[y]=={k} and paired(todo-{x,y},k) for y in todo-{x})
        if not all(paired(r,k) for k,r in enumerate(rows)):continue
        normal=set(x for g in groups for x in g[:len(set(g)&rows[-1])])
        answer.add(tuple(m+(32 if x in normal else 0) for x,m in enumerate(ms)))
    return answer

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("catalog",type=Path);p.add_argument("books",nargs="+",type=Path)
    p.add_argument("--labeled",action="store_true")
    p.add_argument("--replay",action="store_true")
    p.add_argument("--slice",nargs=2,type=int,default=(0,1))
    a=p.parse_args();table=json.loads(a.catalog.read_text());ds=table["degrees"];states=table["visible"]
    records={}
    for b in a.books:
        with gzip.open(b,"rt",encoding="ascii") as f:
            for i,steps in map(json.loads,f):
                assert i not in records;records[i]=steps
    assert set(records)==set(range(len(states)))
    extensions=empty=rup=adds=0
    for i in list(range(len(states)))[a.slice[0]::a.slice[1]]:
        ext=list(source["choices"](states[i],ds))
        if a.labeled:assert set(map(tuple,ext))==labeled(states[i],ds)
        extensions+=len(ext)
        steps=records[i]
        if steps is None:assert not ext;empty+=1
        else:
            assert ext and steps[-1]=="0"
            if a.replay:source["base"]["proof"]["check"](source["formula"](states[i],ds,ext),steps)
            rup+=1;adds+=len(steps)
    print("all",len(states),"indices covered; shard",a.slice,"hidden-row options",extensions,
          "empty",empty,"RUP",rup,"additions",adds,flush=True)
