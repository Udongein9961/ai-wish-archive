"""Collect and replay four- and five-root proofs for a selected degree family."""
import argparse
import gzip
import json
import runpy
from pathlib import Path
HERE=Path(__file__).resolve().parent
gp=runpy.run_path(str(HERE/"six-eight-group-proof.py"))
fp=runpy.run_path(str(HERE/"six-eight-four.py"))
cro=runpy.run_path(str(HERE/"six-eight-cross.py"))
SHAPES=["888777","887777","887776","887766","887666","886666"]
SINGLE=["877777","877776","877766","877666","876666"]

def read(file):
    if not file.exists():return
    try:
        with gzip.open(file,"rt",encoding="ascii") as f:
            for line in f:
                if not line.endswith("\n"):break
                yield json.loads(line)
    except EOFError:pass
def tables(shapes):
    return {s:json.loads((HERE/f"six-eight-{s}-reduced.json").read_text()) for s in shapes}
def check_partition(tab):
    ds=tab["degrees"];states=tab["states"];four=tab["four"]
    assert sorted([i for i,_,_ in four["covered"]]+[i for _,_,ids in tab["groups"] for i in ids])==list(range(len(states)))
    tbl={}
    for i,j,coords in four["covered"]:
        fn,k,ordered,anchor=four["references"][j];d=tuple(ds[c] for c in coords);hidden=[v for a,v in enumerate(ds) if a not in coords]
        assert len(set(coords))==4 and max(hidden)<=7 and (not ordered or max(hidden)<=min(d))
        shape="".join(map(str,d));assert fn.startswith(f"six-eight-four-{shape}")
        if shape not in tbl:tbl[shape]=json.loads((HERE/f"six-eight-four-{shape}.json").read_text())["masks"]
        p=cro["strip"](tuple(coords));assert cro["canonical"](d,tuple(sorted(p[m] for m in states[i])))==tuple(tbl[shape][k])

def collect(tab,freeze,missing):
    req={};five=[];uncovered={};nrefs=0
    for s,t in tab.items():
        check_partition(t)
        for name,i,ordered,anchor in t["four"]["references"]:
            shape=name.split("-")[3].split(".")[0]
            req.setdefault((shape,i,ordered,anchor),set()).add(name)
        rec={}
        for file in sorted(HERE.glob(f"six-eight-{s}-reduced-*.jsonl.gz")):
            is_anchor="anchor" in file.name
            for i,steps in read(file):
                if i not in rec or len(steps)<len(rec[i][1]):rec[i]=is_anchor,steps
        assert all(0<=i<len(t["groups"]) for i in rec)
        uncovered[s]=[i for i in range(len(t["groups"])) if i not in rec]
        n=sum(len(t["groups"][i][2]) for i in uncovered[s])
        print(s,"covered states",len(t["states"])-n,"of",len(t["states"]),"pending five-root groups",len(uncovered[s]),flush=True)
        for i,(a,steps) in sorted(rec.items()):five.append(["five",s,i,a,steps])
    if missing:missing.write_text(json.dumps(uncovered,separators=(",",":")))
    if not freeze:return
    assert not any(uncovered.values())
    waiting={};frozen={}
    for key,files in req.items():
        for name in files:waiting.setdefault(name,{})[key[1]]=key
    for name,targets in waiting.items():
        for i,steps in read(HERE/name):
            if i not in targets:continue
            key=targets[i]
            if key not in frozen or len(steps or ())<len(frozen[key] or ()):frozen[key]=steps
    assert frozen.keys()==req.keys()
    records=[["four",*key,steps] for key,steps in sorted(frozen.items())]+five
    with gzip.open(freeze,"wt",encoding="ascii",compresslevel=6) as f:
        for record in records:f.write(json.dumps(record,separators=(",",":"))+"\n")
    print("frozen",len(frozen),"four-root proofs and",len(five),"five-root proofs",
          sum(len(r[-1] or ()) for r in records),"RUP additions")

def replay(tab,archive,res,step):
    required4=set();required5=set()
    for s,t in tab.items():
        check_partition(t)
        for name,i,o,a in t["four"]["references"]:required4.add((name.split("-")[3].split(".")[0],i,o,a))
        required5.update((s,i) for i in range(len(t["groups"])))
    passed=count=0
    for j,record in enumerate(read(archive)):
        if record[0]=="four":
            _,shape,i,o,a,proof=record;required4.remove((shape,i,o,a))
            if j%step!=res:continue
            masks=json.loads((HERE/f"six-eight-four-{shape}.json").read_text())["masks"][i]
            if proof is None:assert 15 in masks
            else:gp["base"]["proof"]["check"](fp["formula"](masks,tuple(map(int,shape)),o,a),proof)
        else:
            _,s,i,a,proof=record;required5.remove((s,i))
            if j%step!=res:continue
            ds,ms,ext=gp["regen"](tab[s]["groups"][i],tab[s]["states"])
            gp["base"]["proof"]["check"](gp["five"]["formula"](ms,ds,ext,a),proof)
        passed+=1;count+=len(proof or ())
    assert not required4 and not required5
    print("complete assignment coverage; replayed",passed,"records",count,"RUP additions",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--freeze",type=Path)
    p.add_argument("--replay",type=Path);p.add_argument("--missing",type=Path)
    p.add_argument("--one",action="store_true",help="select the five spectra with exactly one degree-eight root")
    p.add_argument("--slice",nargs=2,type=int,default=(0,1));o=p.parse_args()
    tab=tables(SINGLE if o.one else SHAPES)
    if o.replay:replay(tab,o.replay,*o.slice)
    else:collect(tab,o.freeze,o.missing)
