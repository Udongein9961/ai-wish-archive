"""Regenerate the exact hidden rows for a group and certify its Boolean projection."""
import argparse
import gzip
import json
import runpy
from functools import lru_cache
from itertools import permutations
from pathlib import Path
HERE=Path(__file__).resolve().parent
five=runpy.run_path(str(HERE/"six-eight-views.py"));base=five["base"]

@lru_cache(None)
def maps(shape):
    ordered=tuple(sorted(shape,reverse=True))
    return [tuple(sum(((m>>k)&1)<<j for j,k in enumerate(p)) for m in range(64))
            for p in permutations(range(6)) if tuple(shape[k] for k in p)==ordered]
def canonical(full,ds):
    return min(tuple(sorted(t[m] for m in full)) for t in maps(tuple(ds)))
def regen(group,states):
    code,ms,ids=group;ds=list(map(int,code));wanted={tuple(states[i]) for i in ids}
    selected=[];found=set()
    for full in five["choices"](ms,ds):
        key=canonical(full,ds)
        if key in wanted:selected.append(full);found.add(key)
    assert found==wanted
    return ds,ms,selected

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("table",type=Path);p.add_argument("book",type=Path)
    p.add_argument("--replay",action="store_true");p.add_argument("--anchor",action="store_true")
    p.add_argument("--slice",type=int,nargs=2,default=(0,1));p.add_argument("--budget",type=int,default=5000)
    p.add_argument("--ids",type=int,nargs="+");p.add_argument("--limit",type=int)
    a=p.parse_args();tab=json.loads(a.table.read_text());states=tab["states"];groups=tab["groups"]
    certified=[r[0] for r in tab.get("four",{}).get("covered",[])]
    assert sorted(certified+[i for _,_,ids in groups for i in ids])==list(range(len(states)))
    records={}
    if a.book.exists():
        with gzip.open(a.book,"rt",encoding="ascii") as f:
            for i,steps in map(json.loads,f):assert i not in records;records[i]=steps
    ids=(a.ids if a.ids is not None else list(range(len(groups))))[a.slice[0]::a.slice[1]]
    if a.limit:ids=ids[:a.limit]
    for i in ids:
        if i in records and not a.replay:continue
        ds,ms,ext=regen(groups[i],states)
        f=five["formula"](ms,ds,ext,a.anchor)
        if a.replay:base["proof"]["check"](f,records[i]);continue
        with base["Solver"](name="glucose4",bootstrap_with=f,with_proof=True) as s:
            s.conf_budget(a.budget);ok=s.solve_limited()
            if ok is not False:
                print(i,"SAT" if ok else "budget",flush=True);continue
            steps=[]
            for line in s.get_proof() or []:
                if line.startswith("d "):continue
                steps.append(line)
                if line=="0":break
            if not steps or steps[-1]!="0":steps.append("0")
        base["proof"]["check"](f,steps)
        with gzip.open(a.book,"at",encoding="ascii") as f:f.write(json.dumps([i,steps],separators=(",",":"))+"\n")
        records[i]=steps
        if len(records)%50==0:print("certified",len(records),flush=True)
    print("certified",sum(i in records for i in ids),"of",len(ids),"groups",flush=True)
