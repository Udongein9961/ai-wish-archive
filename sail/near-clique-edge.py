"""A high-codegree pair in a host with no monochromatic six-clique, allowing fourteen-edge six-sets."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import argparse,json,runpy

HERE=Path(__file__).parent
old=runpy.run_path(str(HERE/"edge-codegree-nine.py"));spect=old["spect"];lib=old["lib"];host=old["host"]
support=runpy.run_path(str(HERE/"root-link-support.py"))["support"]


def necessary(g,allow_six=False,observers=10):
    n=len(g);full=(1<<n)-1
    if any(row.bit_count()>min(5,observers) for row in g):return False
    for c in (1,0):
        h=g if c else tuple(full^(1<<i)^r for i,r in enumerate(g))
        for x,y in combinations(range(n),2):
            if not h[x]>>y&1:continue
            common=h[x]&h[y]
            if common.bit_count()>((3 if allow_six else 2) if c else 5):return False
            for z in spect["vertices"](common):
                count=(common&h[z]).bit_count()
                if count>((1 if allow_six else 0) if c else (3 if allow_six else 2)):return False
                if not c:
                    for v in spect["vertices"](common&h[z]):
                        if (h[v]&common&h[z]).bit_count()>(1 if allow_six else 0):return False
    return True


@lru_cache(None)
def shapes(k,allow_six=False,observers=10):
    if k==0:return [()]
    out=set()
    for g in shapes(k-1,allow_six,observers):
        for mask in range(1<<(k-1)):
            h=tuple(row|((mask>>i&1)<<(k-1)) for i,row in enumerate(g))+(mask,)
            if necessary(h,allow_six,observers):out.add(spect["canonical"](h))
    return sorted(out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("order",type=int,choices=(31,33));p.add_argument("codegree",type=int,choices=range(6,11))
    p.add_argument("first",type=int);p.add_argument("second",type=int);p.add_argument("--balanced",action="store_true")
    p.add_argument("--allow-six",action="store_true",help="do not assume monochromatic six-cliques are absent")
    p.add_argument("--is-maximum",action="store_true",help="select a pair of maximum own-color codegree across both colors")
    p.add_argument("--cap-roots",type=int,default=0)
    p.add_argument("--slice",nargs=2,type=int,default=(0,1));p.add_argument("--extend",action="store_true");p.add_argument("--limit",type=int)
    p.add_argument("--solver",default="cadical195");p.add_argument("--budget",type=int,default=15000);p.add_argument("--proof-root",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args();n=a.order;k=a.codegree;assert k<=min(a.first,a.second)
    if a.balanced:assert n==33 and a.first==a.second==8
    observers=n+k-2*(a.first+a.second)
    raw=shapes(k-1,a.allow_six,max(0,observers)) if observers>=0 else []
    gset=[g for g in raw if spect["matching_cover"](g,observers)]
    print("up to isomorphism",len(raw),"matched",len(gset),flush=True);results={}
    if a.extend:
        for i in list(range(a.slice[0],len(gset),a.slice[1]))[:a.limit]:
            try:
                s,bounds=old["anchor"](n,gset[i],a.first,a.second,False)
                if a.balanced:bounds=[(8,8)]*33
                s.propagate(bounds);support(s,bounds,lib["Impossible"])
                dest=a.proof_root/f"g{i}" if a.proof_root else None
                results[i]=host["solve"](s,bounds,a.solver,a.budget,dest,clique_cuts=True,maximal_links=None if a.allow_six else 4,
                    tight_four=not a.allow_six,density_roots=0 if a.allow_six else 2,balanced_pairs=3 if a.balanced else 0,
                    balanced_roots=2 if a.balanced else 0,maximum_codegree=k if a.is_maximum else 0,codegree_roots=a.cap_roots)
            except lib["Impossible"] as err:results[i]=(str(err),0)
            if i%20==a.slice[0]:print(i,results[i],flush=True)
    print(Counter(v[0] for v in results.values()),flush=True)
    if a.out:a.out.write_text(json.dumps(dict(graphs=gset,results=results),separators=(",",":"))+"\n")
