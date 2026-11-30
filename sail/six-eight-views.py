"""Root-degree-eight six-cliques at order 33 with one hidden signature coordinate."""
import argparse
import gzip
import json
import runpy
from itertools import combinations
from pathlib import Path
HERE=Path(__file__).resolve().parent
base=runpy.run_path(str(HERE/"six-seven-blue-cnf.py"))
six=runpy.run_path(str(HERE/"six-balanced-stars.py"))
ind=runpy.run_path(str(HERE/"six-high-sum-cover.py"))
private5=[m for m in range(32) if m.bit_count()==2]

def choices(ms,ds):
    nred=2*(ds[-1]-5)
    for positions in combinations(range(12),nred):
        sel=set(positions)
        # Free points with the same visible mask can be ordered red-first.
        if any(i in sel and i-1 not in sel and ms[i-1]==ms[i] for i in range(1,12)):continue
        full=[m+(32 if i in sel else 0) for i,m in enumerate(ms)]
        if any(m.bit_count()>=5 for m in full):continue
        valid=True
        for k in range(6):
            if not six["pairable"](full,1<<k):valid=False;break
            for j in range(k):
                q=1<<j|1<<k
                if sum(m&q==q for m in full)>min(ds[k],ds[j])-5:valid=False;break
            if not valid:break
        if not valid:continue
        if any(sum(m&q==q for m in full)>5-q.bit_count() for q in range(64) if q.bit_count() in (3,4)):continue
        if any(sum(m|other==63 for other in full)<3 for m in full if m.bit_count()==4):continue
        yield full

def formula(ms,ds,ext,anchor=False,hidden=None):
    if not ext:return [[]]
    labels={}
    f=base["formula"]([1,2,4,8,16,31]+list(ms),width=5,sixth=True,hidden_degree=ds[-1] if hidden is None else hidden,
                      signature_cap=4,labels=labels,extra_red=int(anchor),endpoint=anchor)
    names={v:k for k,v in labels.items()}
    def B(x,y):return names["edge",*sorted((x,y))]
    start=max(abs(l) for row in f for l in row)+1
    sel=[]
    for j,full in enumerate(ext):
        v=start+j;sel.append(v)
        masks=private5+[(1<<i)|32 for i in range(5)]+[None]+full
        for i,m in enumerate(full,16):
            f.append([-v,-B(15,i) if m&32 else B(15,i)])
            if m.bit_count()==4:
                for y,other in enumerate(masks):
                    if other is not None and other|m==63:f.append([-v,B(i,y)])
    f.append(sel)
    return f

def candidates(ds,audit):
    if audit:
        states={(0,)*12}
        for j in range(1,6):states=ind["extend"](states,tuple(ds[:j]))
        return sorted(states)
    return six["different_degrees"](33,[tuple(ds[:5])],last=5)[0]

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--degrees",required=True);p.add_argument("--catalog",type=Path,required=True)
    p.add_argument("--regenerate",action="store_true");p.add_argument("--audit",action="store_true")
    p.add_argument("--replay",action="store_true");p.add_argument("--book",type=Path)
    p.add_argument("--slice",type=int,nargs=2,default=(0,1));p.add_argument("--budget",type=int,default=5000)
    p.add_argument("--limit",type=int);p.add_argument("--anchor",action="store_true")
    a=p.parse_args();ds=list(map(int,a.degrees));assert len(ds)==6 and min(ds)>=6 and max(ds)==8
    if a.regenerate:
        states=candidates(ds,False)
        a.catalog.write_text(json.dumps({"degrees":ds,"visible":states},separators=(",",":")))
    table=json.loads(a.catalog.read_text());assert table["degrees"]==ds;states=table["visible"]
    if a.audit:assert list(map(tuple,states))==candidates(ds,True);print("independent five-row states",len(states))
    if a.book is None:quit()
    done=set()
    if a.book.exists():
        with gzip.open(a.book,"rt",encoding="ascii") as stream:
            for i,steps in map(json.loads,stream):
                assert i not in done;done.add(i)
                if a.replay:
                    ext=list(choices(states[i],ds))
                    if steps is None:assert not ext
                    else:base["proof"]["check"](formula(states[i],ds,ext,a.anchor),steps)
    if a.replay:print("checked",len(done),"of",len(states));quit()
    ids=list(range(len(states)))[a.slice[0]::a.slice[1]]
    if a.limit:ids=ids[:a.limit]
    for i in ids:
        if i in done:continue
        ms=states[i];ext=list(choices(ms,ds));steps=None
        if ext:
            f=formula(ms,ds,ext,a.anchor)
            with base["Solver"](name="glucose4",bootstrap_with=f,with_proof=True) as solver:
                solver.conf_budget(a.budget);ok=solver.solve_limited()
                if ok is not False:
                    print(i,"SAT" if ok else "budget",len(ext),flush=True);continue
                steps=[]
                for s in solver.get_proof() or []:
                    if s.startswith("d "):continue
                    steps.append(s)
                    if s=="0":break
                if not steps or steps[-1]!="0":steps.append("0")
            base["proof"]["check"](f,steps)
        with gzip.open(a.book,"at",encoding="ascii") as stream:stream.write(json.dumps([i,steps],separators=(",",":"))+"\n")
        done.add(i)
    print("checked",len(done),"of",len(ids),"requested five-root views",flush=True)
