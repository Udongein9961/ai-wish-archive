"""Stream independently checked six-clique refutations without archiving the same encoding thousands of times."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import argparse
import gzip
import json
import runpy
import zlib

HERE=Path(__file__).parent
six=runpy.run_path(str(HERE/"six-balanced-stars.py"))
Solver=six["host_tools"]()["Solver"]


def check(formula,lines):
    empty=False
    with Solver(name="minisat22",bootstrap_with=formula) as checker:
        for line in lines:
            row=[int(s) for s in line.split()]
            assert row and row[-1]==0 and not empty
            clause=row[:-1]
            consistent,_=checker.propagate(assumptions=[-v for v in clause])
            assert not consistent,"addition failed reverse unit propagation"
            checker.add_clause(clause)
            empty=not clause
    assert empty


def generate(formula):
    with Solver(name="glucose4",bootstrap_with=formula,with_proof=True) as solver:
        assert not solver.solve(),"satisfiable instance requires full witness extraction"
        lines=[]
        for row in solver.get_proof() or []:
            if not row.startswith("d "):
                lines.append(row)
                if row.strip()=="0":
                    break
        if not lines or lines[-1].strip()!="0":
            lines.append("0")
    check(formula,lines)
    return "RUP",lines


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("table",type=Path)
    p.add_argument("proofbook",type=Path)
    p.add_argument("--replay",action="store_true")
    p.add_argument("--seed-partial",type=Path,help="recheck and reuse complete lines from a previous unfinished archive")
    p.add_argument("--balanced",action="store_true")
    p.add_argument("--slice",nargs=2,type=int,default=(0,1))
    p.add_argument("--range",dest="span",nargs=2,type=int)
    a=p.parse_args()
    data=a.table.read_bytes();table=json.loads(data)
    sigs=table["signatures"];n=21+len(sigs[0]);balanced=table.get("balanced",a.balanced)
    assert table.get("order",n)==n and (not balanced or n==33)
    first,last=a.span or (0,len(sigs));r,m=a.slice
    assert 0<=first<=last<=len(sigs) and 0<=r<m
    ids=[i for i in range(first,last) if i%m==r]
    header=[sha256(data).hexdigest(),n,balanced,first,last,r,m,len(ids)]
    counts=Counter();additions=0
    seeded={}
    if a.seed_partial:
        assert not a.replay
        stream=zlib.decompressobj(16+zlib.MAX_WBITS)
        lines=stream.decompress(a.seed_partial.read_bytes()).split(b"\n")[:-1]
        assert json.loads(lines[0])==header
        for index,raw in zip(ids,lines[1:]):
            row=json.loads(raw);assert row[0]==index;seeded[index]=row
        assert len(seeded)==len(lines)-1
        print("rechecking previous entries",len(seeded),flush=True)
    path=a.proofbook if a.replay else a.proofbook.with_suffix(a.proofbook.suffix+".partial")
    if not a.replay and a.proofbook.exists():
        p.error("a completed archive exists; use --replay")
    with gzip.open(path,"rt" if a.replay else "xt",encoding="ascii") as f:
        if a.replay:
            assert json.loads(next(f))==header
        else:
            print(json.dumps(header),file=f)
        for i in ids:
            expected=json.loads(next(f)) if a.replay else seeded.pop(i,None)
            def consume(formula):
                if expected is None:
                    return generate(formula)
                assert expected[:2]==[i,"RUP"]
                check(formula,expected[2]);return "RUP",expected[2]
            outcome,proof=six["extension"](sigs[i],"glucose4",0,None,n,balanced,
                matching_cuts=True,matching_support=True,formula_consumer=consume)
            entry=[i,outcome,proof]
            if expected is not None:assert entry==expected
            if not a.replay:
                print(json.dumps(entry,separators=(",",":")),file=f,flush=True)
            counts[outcome]+=1
            additions+=len(proof) if isinstance(proof,list) else 0
            if sum(counts.values())%100==0:print("checked",sum(counts.values()),"of",len(ids),flush=True)
        if a.replay:
            assert not f.readline()
    if not a.replay:
        path.rename(a.proofbook)
    print(n,dict(counts),additions,"verified RUP additions",flush=True)
