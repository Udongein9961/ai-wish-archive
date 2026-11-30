"""Four visible roots, two concealed roots of red block degree six or seven."""
import argparse
import gzip
import json
import runpy
from threading import Timer
from pathlib import Path
HERE=Path(__file__).resolve().parent
single=runpy.run_path(str(HERE/"six-eight-views.py"))
double=runpy.run_path(str(HERE/"six-seven-two-hidden.py"))
base=single["base"]

def formula(ms,ds,ordered=False,anchor=0):
    if 15 in ms:return [[]]
    hidden=((10,10),(10,10)) if ordered and ds[-1]==6 else ((9,10),(9,10))
    f,labels=double["formula"](ms,hidden_blue=hidden,cap=4,return_labels=True,extra_red=anchor)
    names={v:i for i,v in labels.items()};a,b,start=14,15,17
    def B(x,y):return names["edge",*sorted((x,y))]
    for x,m in enumerate(ms,start):
        if m.bit_count()==3:
            f.append([B(a,x)]);f.append([B(b,x)])
        if m.bit_count()==2 and any(d<8 and not m>>k&1 for k,d in enumerate(ds)):
            f.append([B(a,x),B(b,x)])
    if ordered and ds[-1]==6:
        from collections import Counter
        raw=json.loads((HERE/"neighbor-types-33.json").read_text())["signedProfiles"]
        root=Counter((*ds,6,6));avail=set()
        for pop in raw:
            for flip in (False,True):
                left={d:pop.get(str(16-d if flip else d),0)-root[d] for d in range(6,11)}
                if min(left.values())>=0:avail.update(16-d for d,k in left.items() if k)
        assert avail
        masks=[m for m in range(16) if m.bit_count()==2]+[1,2,4,8]*2+[15,15,0]+list(ms)
        pool=base["IDPool"](start_from=max(abs(j) for row in f for j in row)+1)
        for x,m in enumerate(masks):
            if x in (a,b):continue
            ls=[B(x,y) for y in range(29) if x!=y]
            low=2*min(avail)-4+m.bit_count();hi=2*max(avail)-4+m.bit_count()
            f.extend(base["CardEnc"].atleast(ls,bound=low,vpool=pool).clauses)
            f.extend(base["CardEnc"].atmost(ls,bound=hi,vpool=pool).clauses)
    return f

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--degrees",required=True)
    p.add_argument("--catalog",type=Path,required=True);p.add_argument("--book",type=Path)
    p.add_argument("--regenerate",action="store_true");p.add_argument("--audit",action="store_true")
    p.add_argument("--replay",action="store_true");p.add_argument("--slice",nargs=2,type=int,default=(0,1))
    p.add_argument("--budget",type=int,default=5000);p.add_argument("--limit",type=int)
    p.add_argument("--ordered",action="store_true")
    p.add_argument("--anchor",type=int,default=0)
    p.add_argument("--start",type=int,default=0)
    p.add_argument("--ids",type=int,nargs="+")
    p.add_argument("--seconds",type=float,help="interrupt a solver trial after this wall time and leave it open")
    p.add_argument("--max-proof",type=int,help="leave long proofs to a separate run")
    opt=p.parse_args();ds=tuple(map(int,opt.degrees));assert len(ds)==4 and ds[0]==8 and ds==tuple(sorted(ds,reverse=True))
    if opt.regenerate:
        states=single["six"]["different_degrees"](33,[ds],last=4)[0]
        opt.catalog.write_text(json.dumps({"visibleDegrees":ds,"masks":states},separators=(",",":")))
    t=json.loads(opt.catalog.read_text());assert tuple(t["visibleDegrees"])==ds;states=t["masks"]
    if opt.audit:
        checks={(0,)*12}
        for i in range(1,5):checks=single["ind"]["extend"](checks,ds[:i])
        assert sorted(checks)==list(map(tuple,states));print("audited",len(states),flush=True)
    if not opt.book:quit()
    done=set()
    if opt.book.exists():
        with gzip.open(opt.book,"rt",encoding="ascii") as r:
            for i,proof in map(json.loads,r):
                assert i not in done;done.add(i)
                if opt.replay:
                    if proof is None:assert 15 in states[i]
                    else:base["proof"]["check"](formula(states[i],ds,opt.ordered,opt.anchor),proof)
    if opt.replay:print("replayed",len(done),"cases");quit()
    ids=(opt.ids if opt.ids else list(range(opt.start,len(states))))[opt.slice[0]::opt.slice[1]]
    if opt.limit:ids=ids[:opt.limit]
    for i in ids:
        if i in done:continue
        steps=None
        if 15 not in states[i]:
            cnf=formula(states[i],ds,opt.ordered,opt.anchor)
            with base["Solver"](name="glucose4",bootstrap_with=cnf,with_proof=True) as s:
                s.conf_budget(opt.budget)
                timer=Timer(opt.seconds,s.interrupt) if opt.seconds else None
                if timer:timer.start()
                try:ok=s.solve_limited(expect_interrupt=bool(timer))
                finally:
                    if timer:timer.cancel();timer.join()
                if ok is not False:
                    print(i,"SAT" if ok else "budget",flush=True);continue
                steps=[]
                for row in s.get_proof() or []:
                    if row.startswith("d "):continue
                    steps.append(row)
                    if row=="0":break
                if not steps or steps[-1]!="0":steps.append("0")
            if opt.max_proof and len(steps)>opt.max_proof:
                print(i,"long proof",len(steps),flush=True);continue
            base["proof"]["check"](cnf,steps)
        with gzip.open(opt.book,"at",encoding="ascii") as w:w.write(json.dumps([i,steps],separators=(",",":"))+"\n")
        done.add(i)
    print("checked",len(done),"of",len(ids),flush=True)
