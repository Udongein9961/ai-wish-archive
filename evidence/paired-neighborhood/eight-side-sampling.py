"""Add all eight seven-pair deletions to the sixteen-leaf packing problem."""
import argparse
from itertools import combinations
from pathlib import Path
import gzip
import json
import runpy
from pysat.card import CardEnc,EncType
from pysat.solvers import Solver

HERE=Path(__file__).resolve().parent
lib=runpy.run_path(str(HERE/"paired-internal-maximum.py"))


def formula(m,shape,cap):
    f,E,T,fixed=lib["problem"](8,5,m,shape,cap);top=max(abs(v) for cl in f for v in cl)
    def bound(ls,k,guard=()):
        nonlocal top
        if k>=len(ls):return
        if k<0:f.append(list(guard));return
        cnf=CardEnc.atmost(ls,bound=k,top_id=top,encoding=EncType.seqcounter);top=max(top,cnf.nv)
        f.extend([*guard,*cl] for cl in cnf.clauses)
    for i in range(8):
        pair={2*i,2*i+1}
        mandatory=[tri for tri in fixed if pair.isdisjoint(tri)]
        # A physical packing has at least m-16 blocks meeting this marked pair.
        meeting=[v for tri,v in T.items() if not pair.isdisjoint(tri)]
        hits=sum(not pair.isdisjoint(tri) for tri in fixed)
        bound([-v for v in meeting],len(meeting)-(m-16-hits))
        top+=1;equality=top
        # If fewer than m-15 blocks meet the pair, the 16 surviving blocks have maximum degree four.
        bound([-v for v in meeting],len(meeting)-(m-15-hits),[equality])
        for x in set(range(16))-pair:
            incidence=[v for tri,v in T.items() if x in tri and pair.isdisjoint(tri)]
            bound(incidence,4-sum(x in tri for tri in mandatory),[-equality])
    return f,E,T,fixed


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("m",type=int);p.add_argument("out",type=Path)
    p.add_argument("--cap",type=int,default=8);p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--slice",nargs=2,type=int,default=(0,1));p.add_argument("--budget",type=int,default=40000)
    p.add_argument("--replay",action="store_true");z=p.parse_args();z.archive.mkdir(exist_ok=True,parents=True)
    cases=list(lib["shapes"](8,5));out={}
    for i in range(z.slice[0],len(cases),z.slice[1]):
        f,E,T,fixed=formula(z.m,cases[i],z.cap);path=z.archive/f"g{i}.json.gz"
        if path.exists():
            with gzip.open(path,"rt") as stream:rec=json.load(stream)
        elif z.replay:raise ValueError(i)
        else:
            with Solver(name="glucose4",bootstrap_with=f,with_proof=True) as solver:
                solver.conf_budget(z.budget);ans=solver.solve_limited();rec={}
                if ans:
                    M=set(solver.get_model())
                    rec=dict(edges=sorted(e for e,v in E.items() if v in M),blocks=sorted(fixed+[t for t,v in T.items() if v in M]))
                if ans is False:
                    steps=[]
                    for v in solver.get_proof() or []:
                        if not v.startswith("d "):steps.append(v)
                        if v.strip()=="0":break
                    if not steps or steps[-1]!="0":steps.append("0")
                    rec=dict(proof=steps)
        if "proof" in rec:
            lib["check"](f,rec["proof"]);status="excluded"
        elif rec:
            lib["verify_witness"](8,5,z.m,cases[i],z.cap,rec)
            for j in range(8):
                ts=[tri for tri in rec["blocks"] if not {2*j,2*j+1}.intersection(tri)]
                assert len(ts)<=16 and (len(ts)<16 or max(sum(x in tri for tri in ts) for x in range(16))<=4)
            status="local model"
        else:status="unresolved"
        if rec and not path.exists():
            with gzip.open(path,"wt") as stream:json.dump(rec,stream,separators=(",",":"))
        out[i]=status;z.out.write_text(json.dumps(out)+"\n");print(i,status,flush=True)
