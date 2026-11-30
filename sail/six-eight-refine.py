"""Refine difficult four-root views by revealing one lower-degree root at a time."""
from itertools import combinations
from pathlib import Path
import argparse
import gzip
import json
import runpy
HERE=Path(__file__).resolve().parent
five=runpy.run_path(str(HERE/"six-eight-views.py"));base=five["base"]

def subcases(ms,ds):
    cases=[]
    for r in range(6,min(ds[-1],7)+1):
        for s in sorted(five["ind"]["extend"]({tuple(ms)},tuple(ds)+(r,))):
            if any(m.bit_count()>=4 for m in s):continue
            ext=[v for rr in range(6,r+1) for v in five["choices"](s,(*ds,r,rr))]
            if ext:cases.append((r,s,ext))
    return cases

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--catalog",type=Path,required=True)
    p.add_argument("--ids",type=int,nargs="+",required=True);p.add_argument("--book",type=Path,required=True)
    p.add_argument("--anchor",action="store_true");p.add_argument("--budget",type=int,default=3000)
    p.add_argument("--replay",action="store_true");a=p.parse_args()
    src=json.loads(a.catalog.read_text());ds=tuple(src["visibleDegrees"]);states=src["masks"]
    records={}
    if a.book.exists():
        with gzip.open(a.book,"rt",encoding="ascii") as f:
            for i,j,steps in map(json.loads,f):
                assert (i,j) not in records;records[i,j]=steps
    for i in a.ids:
        opts=subcases(states[i],ds);print("four-root",i,"subviews",len(opts),flush=True)
        for j,(d,ms,ext) in enumerate(opts):
            cnf=None
            if (i,j) not in records or a.replay:cnf=five["formula"](ms,(*ds,d,6),ext,a.anchor,(6,d))
            if a.replay:
                base["proof"]["check"](cnf,records[i,j]);continue
            if (i,j) in records:continue
            with base["Solver"](name="glucose4",bootstrap_with=cnf,with_proof=True) as solver:
                solver.conf_budget(a.budget);ok=solver.solve_limited()
                if ok is not False:
                    print(i,j,"SAT" if ok else "budget",flush=True);continue
                steps=[]
                for line in solver.get_proof() or []:
                    if line.startswith("d "):continue
                    steps.append(line)
                    if line=="0":break
                if not steps or steps[-1]!="0":steps.append("0")
            base["proof"]["check"](cnf,steps)
            with gzip.open(a.book,"at",encoding="ascii") as f:
                f.write(json.dumps([i,j,steps],separators=(",",":"))+"\n")
            records[i,j]=steps
        print("resolved",sum((i,j) in records for j in range(len(opts))),"of",len(opts),flush=True)
