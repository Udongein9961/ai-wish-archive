"""Cross-check remaining six-column extensions against every eligible four-root projection."""
from functools import lru_cache
from itertools import combinations,permutations
from pathlib import Path
import argparse
import gzip
import json
import runpy
HERE=Path(__file__).resolve().parent
refine=runpy.run_path(str(HERE/"six-eight-refine.py"))
shapes=["8888","8887","8886","8877","8876","8866","8777","8776","8766","8666"]

def readbook(file):
    out={}
    if not file.exists():return out
    try:
        with gzip.open(file,"rt",encoding="ascii") as f:
            for line in f:
                if not line.endswith("\n"):break
                i,steps=json.loads(line);assert i not in out
                out[i]=None if steps is None else len(steps)
    except EOFError:pass
    return out

@lru_cache(None)
def perms4(ds):
    return [[sum(((m>>i)&1)<<j for j,i in enumerate(p)) for m in range(16)]
            for p in permutations(range(4)) if tuple(ds[j] for j in p)==ds]

@lru_cache(None)
def canonical(ds,ms):
    return min(tuple(sorted(p[m] for m in ms)) for p in perms4(ds))

@lru_cache(None)
def strip(cols):
    return tuple(sum(((m>>k)&1)<<j for j,k in enumerate(cols)) for m in range(64))

def evidence():
    seen={}
    for shape in shapes:
        path=HERE/f"six-eight-four-{shape}.json"
        if not path.exists():continue
        ds=tuple(map(int,shape));tables=json.loads(path.read_text())["masks"]
        broad=readbook(HERE/f"six-eight-four-{shape}.jsonl.gz")
        for file in HERE.glob(f"six-eight-four-{shape}-fast-*.jsonl.gz"):broad.update(readbook(file))
        broad.update(readbook(HERE/f"six-eight-four-{shape}-anchor.jsonl.gz"))
        ordered=readbook(HERE/f"six-eight-four-{shape}-ordered.jsonl.gz")
        for i,ms in enumerate(tables):
            if i in broad:seen[ds,tuple(ms)]=("broad",i)
            elif i in ordered:seen[ds,tuple(ms)]=("ordered",i)
    return seen

def covered(full,degs,seen):
    for visi in combinations(range(6),4):
        hidden=[degs[k] for k in range(6) if k not in visi]
        if max(hidden)>=8:continue
        dd=tuple(degs[k] for k in visi);p=strip(visi)
        k=dd,canonical(dd,tuple(sorted(p[m] for m in full)))
        rec=seen.get(k)
        if rec and (rec[0]=="broad" or max(hidden)<=min(dd)):return True
    return False

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--shape",required=True)
    p.add_argument("--ids",nargs="*",type=int);p.add_argument("--out",type=Path)
    a=p.parse_args();ds=tuple(map(int,a.shape));table=json.loads((HERE/f"six-eight-four-{a.shape}.json").read_text())
    seen=evidence();todo=[];done=remaining=0
    for i in range(len(table["masks"])) if a.ids is None else a.ids:
        ms=table["masks"][i]
        if (ds,tuple(ms)) in seen:continue
        pending=[]
        for j,(r,v,ext) in enumerate(refine["subcases"](ms,ds)):
            left=[]
            for t,full in enumerate(ext):
                h=5+sum(m>>5&1 for m in full)//2
                if not covered(full,(*ds,r,h),seen):left.append(t)
            if left:pending.append([j,left])
        if pending:
            todo.append([i,pending]);remaining+=sum(len(v) for _,v in pending)
        else:done+=1
    if a.out:a.out.write_text(json.dumps(todo,separators=(",",":"))+"\n")
    print(a.shape,"additional four-views covered",done,"pending four-views",len(todo),
          "pending fifth views",sum(len(r) for _,r in todo),"remaining hidden rows",remaining,flush=True)
