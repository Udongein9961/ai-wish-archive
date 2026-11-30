"""Freeze and reconstruct a complete certificate cover of the six degree-seven case."""
import argparse
import gzip
import json
import runpy
from itertools import permutations
from pathlib import Path
HERE=Path(__file__).resolve().parent
base=runpy.run_path(str(HERE/"six-seven-blue-cnf.py"))
def load(name):return json.loads((HERE/name).read_text())
def book(path,live=False):
    if not path.exists():return
    try:
        with gzip.open(path,"rt",encoding="ascii") as f:
            for line in f:
                if not line.endswith("\n"):
                    assert live;break
                yield json.loads(line)
    except EOFError:
        if not live:raise

def inputs():
    data=load("six-general-33-max7.json")["signatures"]
    six=[i for i in load("six-seven-small.json") if sum(m.bit_count() for m in data[i])==24]
    groups=load("six-seven-five-projection.json")
    assert len(six)==9160 and sorted(i for _,ids in groups for i in ids)==six
    return data,six,groups

def verify_assignments(data,groups):
    perms=[[sum(((m>>j)&1)<<k for k,j in enumerate(p)) for m in range(32)] for p in permutations(range(5))]
    strips=[[((m>>(j+1))<<j)|(m&((1<<j)-1)) for m in range(64)] for j in range(6)]
    for ms,ids in groups:
        orbit={tuple(sorted(t[m] for m in ms)) for t in perms}
        for i in ids:assert any(tuple(sorted(t[m] for m in data[i])) in orbit for t in strips)

def assemble(target,remaining):
    data,six,groups=inputs();verify_assignments(data,groups)
    main={};single={}
    for tag,files in [
        ("point", [f"six-seven-six-{j}-rup.jsonl.gz" for j in range(3)]
                  +["six-seven-six-uniform-rup.jsonl.gz","six-seven-six-one-three-rup.jsonl.gz",
                    "six-seven-six-sample-rup.jsonl.gz","six-seven-six-residual.jsonl.gz"]),
        ("anchor",["six-seven-six-exceptional-pilot.jsonl.gz","six-seven-six-residual-anchor.jsonl.gz"]),
        ("view",[f"six-seven-five-view-{j}.jsonl.gz" for j in range(3)]+["six-seven-five-view-pilot.jsonl.gz"]),
        ("viewanchor",["six-seven-five-view-strong.jsonl.gz"]),
    ]:
        table=main if tag.startswith("view") else single
        for name in files:
            for i,steps in book(HERE/name,True):
                rec=[tag,i,steps]
                if i not in table or len(steps)<len(table[i][2]):table[i]=rec
    records=[];missing=[]
    for i,(_,ids) in enumerate(groups):
        if i in main and (not all(j in single for j in ids) or
                          len(main[i][2])<sum(len(single[j][2]) for j in ids)):
            records.append(main[i])
        else:
            for j in ids:
                if j in single:records.append(single[j])
                else:missing.append(j)
    print("uncovered",len(missing),"of",len(six),flush=True)
    if remaining:remaining.write_text(json.dumps(sorted(missing),separators=(",",":"))+"\n")
    if target:
        assert not missing,"partial results are not a final certificate"
        with gzip.open(target,"wt",encoding="ascii",compresslevel=6) as f:
            for r in records:f.write(json.dumps(r,separators=(",",":"))+"\n")
        print("frozen",len(records),"proofs",sum(len(r[2]) for r in records),"RUP additions")

def replay(target,slice_):
    data,six,groups=inputs();verify_assignments(data,groups)
    covered=set();n=additions=0;res,step=slice_;assert 0<=res<step
    for row,(tag,i,trail) in enumerate(book(target)):
        if tag in ("view","viewanchor"):
            ms,ids=groups[i]
            if row%step==res:
                cnf=base["formula"]([1,2,4,8,16,31]+ms,width=5,sixth=True,
                                    extra_red=int(tag=="viewanchor"),endpoint=tag=="viewanchor")
        else:
            assert tag in ("point","anchor");ids=[i]
            if row%step==res:
                cnf=base["formula"](data[i],extra_red=int(tag=="anchor"),endpoint=tag=="anchor")
        assert not covered.intersection(ids);covered.update(ids)
        if row%step==res:
            base["proof"]["check"](cnf,trail);n+=1;additions+=len(trail)
    assert covered==set(six)
    print("replayed",n,"proofs and",additions,"additions; full cover has",len(covered),"cases")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--freeze",type=Path)
    p.add_argument("--replay",type=Path);p.add_argument("--remaining",type=Path)
    p.add_argument("--slice",type=int,nargs=2,default=(0,1));a=p.parse_args()
    if a.replay:replay(a.replay,a.slice)
    else:assemble(a.freeze,a.remaining)
