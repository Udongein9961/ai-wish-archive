"""Regenerate the full signature set and independently check projected assignments."""
import argparse
import json
import runpy
from pathlib import Path
HERE=Path(__file__).resolve().parent
gp=runpy.run_path(str(HERE/"six-eight-group-proof.py"))
fp=runpy.run_path(str(HERE/"six-eight-four.py"))
cro=runpy.run_path(str(HERE/"six-eight-cross.py"))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("prefix",type=Path);p.add_argument("table",type=Path)
    p.add_argument("--rows",action="store_true");p.add_argument("--groups",action="store_true")
    p.add_argument("--four-proofs",action="store_true")
    p.add_argument("--slice",nargs=2,type=int,default=(0,1));o=p.parse_args()
    inp=json.loads(o.prefix.read_text());tab=json.loads(o.table.read_text())
    ds=tuple(inp["degrees"]);states=tab["states"];assert ds==tuple(tab["degrees"])
    if o.rows:
        union=set();count=0
        for ms in inp["visible"]:
            for full in gp["five"]["choices"](ms,ds):
                union.add(gp["canonical"](full,ds));count+=1
        assert sorted(union)==list(map(tuple,states)) and count==tab["extensions"]
        print("six-coordinate catalog verified",count,"extensions",len(states),"states",flush=True)
    four=tab.get("four",{"covered":[],"references":[]})
    assert sorted([i for _,_,ids in tab["groups"] for i in ids]+[i for i,j,cols in four["covered"]])==list(range(len(states)))
    reverse={};books={};tables={}
    for i,j,cols in four["covered"]:
        file,index,ordered,anchor=four["references"][j]
        actual=tuple(ds[k] for k in cols);hidden=[n for k,n in enumerate(ds) if k not in cols]
        assert len(set(cols))==4 and all(0<=k<6 for k in cols) and max(hidden)<=7
        if ordered:assert max(hidden)<=min(actual)
        shape="".join(map(str,actual));assert file.startswith(f"six-eight-four-{shape}")
        if shape not in tables:tables[shape]=json.loads((HERE/f"six-eight-four-{shape}.json").read_text())["masks"]
        row=cro["strip"](tuple(cols))
        assert cro["canonical"](actual,tuple(sorted(row[m] for m in states[i])))==tuple(tables[shape][index])
        reverse[j]=actual,shape
    res,step=o.slice
    if o.groups:
        for group in tab["groups"][res::step]:gp["regen"](group,states)
        print("verified group assignments",len(tab["groups"][res::step]),flush=True)
    if o.four_proofs:
        import gzip
        for j,(file,i,ordered,anchor) in enumerate(four["references"]):
            if j%step!=res:continue
            ds,shape=reverse[j]
            if file not in books:
                with gzip.open(HERE/file,"rt",encoding="ascii") as f:books[file]=dict(map(json.loads,f))
            proof=books[file][i];ms=tables[shape][i]
            if proof is None:assert 15 in ms
            else:gp["base"]["proof"]["check"](fp["formula"](ms,ds,ordered,anchor),proof)
        print("verified four-root certificates",len(four["references"][res::step]),flush=True)
    print("partition",len(states),"six-row states,",len(four["covered"]),"verified four-root assignments")
