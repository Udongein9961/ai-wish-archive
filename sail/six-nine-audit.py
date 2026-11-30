"""Independently cover the maximum-nine degree patterns, signatures and RUP groups."""
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
import argparse
import gzip
import json
import runpy
HERE=Path(__file__).resolve().parent
proof=runpy.run_path(str(HERE/"six-eight-group-proof.py"))
ind=runpy.run_path(str(HERE/"six-high-sum-cover.py"))

def survives(ms,ds):
    red=[{x for x,m in enumerate(ms) if m>>k&1} for k in range(6)]
    h=[(k,red[0]&red[k]) for k in range(1,6) if ds[k]==8]
    if sum(len(a)==2 for k,a in h)>1:return False
    if any(len(a) not in (2,3) or any(ms[x]!=(1|1<<k) for x in a) for k,a in h):return False
    for m in ms:
        missing=[k for k in range(6) if not m>>k&1]
        if len(missing)==2 and len(red[missing[0]]&red[missing[1]])<3:return False
    return True

@lru_cache(None)
def enum(ds):
    if not ds:return {(0,)*12}
    return ind["extend"](enum(ds[:-1]),ds)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--regenerate",action="store_true")
    p.add_argument("--proofs",action="store_true");p.add_argument("--groups",action="store_true")
    p.add_argument("--slice",type=int,nargs=2,default=(0,1));p.add_argument("--status",action="store_true")
    a=p.parse_args();source=json.loads((HERE/"six-general-33-max9.json").read_text())["signatures"]
    signed=json.loads((HERE/"neighbor-types-33.json").read_text())["signedProfiles"]
    source_by={}
    for ms in source:
        ds=tuple(5+sum(m>>k&1 for m in ms)//2 for k in range(6));source_by.setdefault(ds,set()).add(tuple(ms))
    all_cases=all_groups=passed=adds=0
    for low in combinations_with_replacement((6,7,8),5):
        ds=(9,*reversed(low))
        if low.count(8)>2 or sum(ds)>46:continue
        if not any(all(row.get(str(16-d if flip else d),0)>=ds.count(d) for d in set(ds))
                   for row in signed for flip in (False,True)):continue
        inp=source_by.get(ds,set())
        if a.regenerate:assert enum(ds)==inp
        filtered={ms for ms in inp if survives(ms,ds)}
        if not filtered:continue
        shape="".join(map(str,ds));t=json.loads((HERE/f"six-nine-{shape}-groups.json").read_text())
        states=t["states"];groups=t["groups"];assert filtered==set(map(tuple,states)) and len(filtered)==len(states)
        assert sorted(i for _,_,ids in groups for i in ids)==list(range(len(states)))
        all_cases+=len(states);all_groups+=len(groups)
        file=HERE/f"six-nine-{shape}-blue.jsonl.gz";recs={}
        if file.exists():
            with gzip.open(file,"rt",encoding="ascii") as f:
                for i,steps in map(json.loads,f):assert i not in recs;recs[i]=steps
        if a.status:print(shape,len(recs),"/",len(groups),flush=True)
        for i in range(len(groups))[a.slice[0]::a.slice[1]]:
            if a.groups or a.proofs:
                order,ms,ext=proof["regen"](groups[i],states)
                if a.proofs:
                    trail=recs[i];proof["base"]["proof"]["check"](proof["five"]["formula"](ms,order,ext),trail)
                    passed+=1;adds+=len(trail)
    assert all_cases==5190
    print("degree-nine source accepted:",all_cases,"states in",all_groups,"groups;",
          "replayed",passed,"proofs",adds,"additions")
