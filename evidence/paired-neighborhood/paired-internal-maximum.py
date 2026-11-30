"""Classify two root matchings and bound internal opposite-colored blocks on a paired side."""
import argparse
import gzip
from itertools import combinations,combinations_with_replacement
import json
from pathlib import Path
from pysat.card import CardEnc,EncType
from pysat.solvers import Solver
from check_rup import check


def shapes(s,k):
    # The path starting at the internal root has zero edges of the opposite matching.
    for paths in combinations_with_replacement(range(k+1),s-k-1):
        left=k-sum(paths)
        if left<0:continue
        for nc in range(left//2+1):
            for cycles in combinations_with_replacement(range(2,left+1),nc):
                if sum(cycles)==left:yield paths,cycles


def matchings(s,k,shape):
    paths,cycles=shape
    first=[(0,1)];second=[];v=2
    for h in paths:
        first.extend((v+2*j,v+2*j+1) for j in range(h+1))
        second.extend((v+2*j+1,v+2*j+2) for j in range(h))
        v+=2*h+2
    for h in cycles:
        first.extend((v+2*j,v+2*j+1) for j in range(h))
        second.extend(tuple(sorted((v+2*j+1,v+(2*j+2)%(2*h)))) for j in range(h))
        v+=2*h
    assert v==2*s and len(first)==s and len(second)==k
    return first,second


def problem(s,k,m,shape,own_cap):
    n=2*s;points=range(n);first,second=matchings(s,k,shape)
    es=list(combinations(points,2));ids={e:i+1 for i,e in enumerate(es)}
    def lit(x,y):return ids[tuple(sorted((x,y)))]
    clauses=[[-lit(a,b)] for a,b in first]
    for a,b in first:
        for z in set(points)-{a,b}:clauses.append([lit(z,a),lit(z,b)])
    fixed=[tuple(sorted((0,a,b))) for a,b in second]
    occupied={e for t in fixed for e in combinations(t,2)}
    def block(t,guard):
        clauses.extend(guard+[ids[e]] for e in combinations(t,2))
        for z in set(points)-set(t):clauses.append(guard+[-lit(z,x) for x in t])
    for t in fixed:block(t,[])
    selected={};used=set(first)|occupied
    # Every remaining block meets the complement of the internal root's opposite neighbors.
    W={x for e in second for x in e}
    for t in combinations(range(1,n),3):
        if set(t)<=W or any(e in used for e in combinations(t,2)):continue
        b=len(es)+1+len(selected);selected[t]=b
        block(t,[-b])
    top=len(es)+len(selected)
    def atmost(lits,bound):
        nonlocal top
        if bound>=len(lits):return
        if bound<0:clauses.append([]);return
        enc=CardEnc.atmost(lits,bound=bound,top_id=top,encoding=EncType.seqcounter)
        clauses.extend(enc.clauses);top=max(top,enc.nv)
    for e in es:
        vs=[v for t,v in selected.items() if e[0] in t and e[1] in t]
        clauses.extend([[-a,-b] for a,b in combinations(vs,2)])
    for x in points:
        vs=[v for t,v in selected.items() if x in t]
        atmost(vs,k-sum(x in t for t in fixed))
        if own_cap is not None:atmost([-lit(x,y) for y in points if x!=y],own_cap)
    atmost(list(selected.values()),m-k)
    atmost([-v for v in selected.values()],len(selected)-(m-k))
    return clauses,ids,selected,fixed


def verify_witness(s,k,m,shape,cap,w):
    first,second=matchings(s,k,shape);n=2*s
    blue=set(map(tuple,w["edges"]));ts=list(map(tuple,w["blocks"]))
    assert len(ts)==m and len(set(e for t in ts for e in combinations(t,2)))==3*m
    assert max(sum(x in t for t in ts) for x in range(n))==k
    assert {t for t in ts if 0 in t}=={tuple(sorted((0,*e))) for e in second}
    b=lambda x,y:tuple(sorted((x,y))) in blue
    assert all(not b(x,y) and all(b(z,x) or b(z,y) for z in set(range(n))-{x,y}) for x,y in first)
    assert all(all(e in blue for e in combinations(t,2)) and
               all(any(not b(z,x) for x in t) for z in set(range(n))-set(t)) for t in ts)
    if cap is not None:assert max(sum(x!=y and not b(x,y) for y in range(n)) for x in range(n))<=cap


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("size",type=int)
    p.add_argument("degree",type=int);p.add_argument("blocks",type=int);p.add_argument("out",type=Path)
    p.add_argument("--archive",type=Path,required=True);p.add_argument("--own-cap",type=int)
    p.add_argument("--slice",type=int,nargs=2,default=(0,1));p.add_argument("--budget",type=int,default=20000)
    p.add_argument("--replay",action="store_true");z=p.parse_args()
    s,k,m=z.size,z.degree,z.blocks;cases=list(shapes(s,k));out={};z.archive.mkdir(parents=True,exist_ok=True)
    for i in range(z.slice[0],len(cases),z.slice[1]):
        shape=cases[i];path=z.archive/f"g{i}.json.gz";f,edges,selected,fixed=problem(s,k,m,shape,z.own_cap)
        if path.exists():
            with gzip.open(path,"rt") as stream:record=json.load(stream)
        elif z.replay:raise ValueError(f"Missing case {i}")
        else:
            with Solver(name="glucose4",bootstrap_with=f,with_proof=True) as sat:
                sat.conf_budget(z.budget);answer=sat.solve_limited()
                if answer is None:record=None
                elif answer:
                    model=set(sat.get_model());record=dict(edges=sorted(e for e,v in edges.items() if v in model),
                              blocks=sorted(fixed+[t for t,v in selected.items() if v in model]))
                else:
                    tr=[]
                    for line in sat.get_proof() or []:
                        if not line.startswith("d "):tr.append(line)
                        if line.strip()=="0":break
                    if not tr or tr[-1]!="0":tr.append("0")
                    record=dict(proof=tr)
        if record is None:status="unresolved"
        elif "proof" in record:check(f,record["proof"]);status="contradiction"
        else:verify_witness(s,k,m,shape,z.own_cap,record);status="local packing"
        if record is not None and not path.exists():
            with gzip.open(path,"wt") as stream:json.dump(record,stream,separators=(",",":"))
        out[i]=[shape,status];z.out.write_text(json.dumps(out)+"\n")
        print(i,shape,status,flush=True)
