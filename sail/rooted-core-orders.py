"""Classify all universal rows in a densest thirteen- or fourteen-edge six-set, without regularity."""
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
import argparse,json,runpy

HERE=Path(__file__).parent
base=runpy.run_path(str(HERE/"balanced-dense-stars.py"));six=base["base"];lib=base["lib"];host=base["host"]
support=runpy.run_path(str(HERE/"root-link-support.py"))["support"]


def classify(n,roots):
    free=n-16-roots;families=[];profiles=lib["degree_profiles"](n)
    for order in combinations_with_replacement(range(5 if n==31 else 6,11),roots):
        ds=order[::-1]
        if ds.count(5)>2 or 2*(ds[0]-5)+ds[1]-5>free:continue
        needed=Counter(ds)
        if any(all(row[d]>=k for d,k in needed.items()) for row in profiles):families.append(ds)
    return six["different_degrees"](n,families,roots,free,2 if roots==4 else 1)


def exterior(state,bounds,roots):
    n=state.n;t=(n-1)//2;outside=state.all&~((1<<roots)-1)
    updated=list(bounds)
    for x in range(roots,n):
        for c in (0,1):
            inside=(state.g[c][x]&~outside).bit_count()
            for tri,color in state.blocks.items():
                if x not in tri or color!=c:continue
                inside+=1-sum(y<roots for y in tri)
            lo,hi=updated[x];needed=(hi if c else t-lo)-inside
            if needed<=0:continue
            graph=[0]*n
            for y in lib["bits"](outside&state.free[x]&~state.g[1-c][x]):
                graph[y]=state.candidates(x,y,c)&outside
            cap=inside+six["match_upper"](graph,needed)
            updated[x]=(lo,min(hi,cap)) if c else (max(lo,t-cap),hi)
            if updated[x][0]>updated[x][1]:raise lib["Impossible"]("exterior matching")
    return updated


def check(n,roots,sig,solver,budget,sieve,compile_only=False,diamond31=False,certificate=None):
    state=base["instance"](roots,sig,n)
    ds=tuple(5+sum(m>>i&1 for m in sig)//2 for i in range(roots))
    bounds=[(d,d) for d in ds]+[six["outside_bounds"](n,ds)]*(n-roots)
    if diamond31:
        assert n==31 and roots==4
        bounds[4:6]=[(max(6,lo),min(8,hi)) for lo,hi in bounds[4:6]]
    try:
        state.propagate(bounds);support(state,bounds,lib["Impossible"])
        while True:
            tighter=six["profile_bounds"](n,exterior(state,bounds,roots),roots)
            if tighter==bounds:break
            bounds=tighter;state.propagate(bounds)
    except lib["Impossible"] as err:return str(err),0
    if sieve:return "open",0
    return host["solve"](state,bounds,solver,budget,certificate=certificate,compile_only=compile_only,neighborhoods=True,clique_cuts=True,
                         maximal_links=roots,density_roots=roots,symmetries=base["relabelings"](roots,sig),tight_four=True,
                         maximum_codegree=8 if diamond31 else 0,codegree_roots=4 if diamond31 else 0,high_neighborhoods=diamond31)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("order",type=int,choices=(31,33));p.add_argument("roots",type=int,choices=(3,4))
    p.add_argument("--in-table",type=Path);p.add_argument("--table",type=Path);p.add_argument("--extend",action="store_true")
    p.add_argument("--sieve",action="store_true");p.add_argument("--slice",nargs=2,type=int,default=(0,1));p.add_argument("--limit",type=int)
    p.add_argument("--budget",type=int,default=10000);p.add_argument("--solver",default="cadical195");p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.in_table:
        data=json.loads(a.in_table.read_text());assert (data["order"],data["roots"])==(a.order,a.roots)
        sigs=data["signatures"]
    else:
        sigs,sizes=classify(a.order,a.roots)
        if a.table:a.table.write_text(json.dumps(dict(order=a.order,roots=a.roots,levels=sizes,signatures=sigs),separators=(",",":"))+"\n")
    if a.extend or a.sieve:
        checks={}
        for i in list(range(a.slice[0],len(sigs),a.slice[1]))[:a.limit]:
            checks[i]=check(a.order,a.roots,sigs[i],a.solver,a.budget,a.sieve)
            if len(checks)%50==0:print(len(checks),Counter(v[0] for v in checks.values()),flush=True)
        print("results",Counter(v[0] for v in checks.values()),flush=True)
        if a.out:a.out.write_text(json.dumps(checks)+"\n")
