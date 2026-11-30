"""Cover balanced STS(33) by signatures at every universal point of a densest six-set."""
from collections import Counter
from itertools import combinations,permutations
from pathlib import Path
import argparse
import json
import runpy

base=runpy.run_path(str(Path(__file__).with_name("six-balanced-stars.py")))
host=base["host_tools"]()
lib=host["lib"]


def signatures(links):
    width_final=links if links<5 else 6
    states={(0,)*(17-links)}
    sizes=[]
    for width in range(1,width_final+1):
        bit=1<<(width-1)
        caps={2:3,3:1 if links==3 else 2,4:1,5:0}
        limits=[(bit+sum(1<<v for v in subset),cap) for size,cap in caps.items()
                for subset in combinations(range(width-1),size-1)]
        next_states=set()
        for old in states:
            groups=tuple(sorted(Counter(old).items()))
            for picks in base["distributions"](groups,6):
                new=tuple(m for (m,k),a in zip(groups,picks) for _ in range(k-a))+tuple(
                    m|bit for (m,k),a in zip(groups,picks) for _ in range(a))
                if any(sum(x&mask==mask for x in new)>cap for mask,cap in limits):
                    continue
                if all(base["pairable"](new,1<<u) for u in range(width)):
                    next_states.add(base["canonical"](new,width))
        states=next_states
        sizes.append(len(states))
    return sorted(states),sizes


def instance(links,signature,n=33):
    roots=links if links<5 else 6
    state=lib["State"](n)
    edges=[]
    for i,j in combinations(range(6),2):
        red=j<5 or i<links
        state.paint(i,j,int(red))
        if red:
            edges.append((i,j))
    for x,(i,j) in enumerate(edges,6):
        state.block((i,j,x),1)
        for u in range(roots):
            state.paint(u,x,int(u in (i,j)))
    for x,m in enumerate(signature,6+len(edges)):
        for u in range(roots):
            state.paint(u,x,m>>u&1)
    return state


def relabelings(links,signature):
    roots=links if links<5 else 6
    edges=[(x,y) for x,y in combinations(range(6),2) if y<5 or x<links]
    start=6+len(edges)
    n=start+len(signature)
    groups={m:[start+i for i,v in enumerate(signature) if v==m] for m in set(signature)}
    for group in groups.values():
        for x,y in zip(group,group[1:]):
            p=list(range(n));p[x],p[y]=y,x
            yield p
    for q in permutations(range(6)):
        if q==tuple(range(6)) or {q[i] for i in range(roots)}!=set(range(roots)):
            continue
        images=[tuple(sorted((q[i],q[j]))) for i,j in edges]
        if set(images)!=set(edges):
            continue
        moved={m:sum(((m>>i)&1)<<q[i] for i in range(roots)) for m in groups}
        if any(len(groups.get(v,()))!=len(groups[m]) for m,v in moved.items()):
            continue
        p=[*q,*(6+edges.index(e) for e in images),*range(start,n)]
        for m,v in moved.items():
            for x,y in zip(groups[m],groups[v]):
                p[x]=y
        yield p


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("links",type=int,choices=(3,4,5))
    parser.add_argument("--out",type=Path)
    parser.add_argument("--extend",action="store_true")
    parser.add_argument("--density-cuts",action="store_true")
    parser.add_argument("--matching-support",action="store_true")
    parser.add_argument("--lex",action="store_true")
    parser.add_argument("--block-counts",action="store_true")
    parser.add_argument("--pair-cuts",type=int,default=0)
    parser.add_argument("--covered",nargs="*",type=int,default=())
    parser.add_argument("--tight-four",action="store_true",help="bound common neighbors of a four-clique by two when neither color has a six-clique")
    parser.add_argument("--outside",type=int,choices=(0,1,2),default=0,
                        help="require this many exterior points opposite to every pair from them to the fourteen-edge core")
    parser.add_argument("--cases",type=int,nargs="+")
    parser.add_argument("--budget",type=int,default=10000)
    parser.add_argument("--solver",default="cadical195")
    parser.add_argument("--slice",nargs=2,type=int,default=(0,1))
    parser.add_argument("--proof-root",type=Path)
    a=parser.parse_args()
    sigs,sizes=signatures(a.links)
    print("prefix counts",sizes,flush=True)
    report={"links":a.links,"levelSizes":sizes,"signatures":sigs}
    if a.extend:
        residue,step=a.slice
        checks={}
        for i in (a.cases if a.cases is not None else range(residue,len(sigs),step)):
            if a.outside:
                assert a.links==4
                if sigs[i].count(0)<a.outside:continue
            state=instance(a.links,sigs[i]);bounds=[(8,8)]*33
            try:
                outside=set(range(20,20+a.outside))
                for x in outside:
                    for y in (4,5):state.paint(x,y,0)
                state.propagate(bounds)
                if a.matching_support:
                    support=runpy.run_path(str(Path(__file__).with_name("root-link-support.py")))["support"]
                    support(state,bounds,lib["Impossible"])
                dest=a.proof_root/f"links-{a.links}-case-{i}" if a.proof_root else None
                checks[i]=host["solve"](state,bounds,a.solver,a.budget,dest,neighborhoods=True,
                                        clique_cuts=True,maximal_links=a.links,
                                        density_roots=a.links if a.density_cuts else 0,
                                        symmetries=(p for p in relabelings(a.links,sigs[i]) if {p[x] for x in outside}==outside) if a.lex else (),
                                        balanced_roots=(6 if a.links==5 else a.links) if a.block_counts else 0,
                                        balanced_pairs=a.pair_cuts,covered_points=a.covered,tight_four=a.tight_four)
            except lib["Impossible"] as err:
                checks[i]=(str(err),0)
            if i%20==residue or checks[i][0]=="SAT":
                print(i,checks[i],flush=True)
        report["results"]=checks
        print(Counter(r[0] for r in checks.values()),flush=True)
    if a.out:
        a.out.write_text(json.dumps(report,separators=(",",":"))+"\n")
