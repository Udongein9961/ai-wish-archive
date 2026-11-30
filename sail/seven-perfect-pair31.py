"""Cover a red edge between two saturated degree-eight centers when every weak deficit is at least five."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent
edge=runpy.run_path(str(HERE/"diamond-maxedge31.py"))
kit=edge["kit"]
table=runpy.run_path(str(HERE/"diamond-root-types.py"))["local_table"]
Impossible=kit["lib"]["Impossible"]


def saturate(state,bounds):
    for _ in range(64):
        before=tuple((tuple(row) for row in state.g)),tuple(bounds),len(state.blocks)
        kit["support"](state,bounds,Impossible)
        bounds=edge["pivot"]["tighten31"](state,bounds,Impossible)
        for p in (0,1):
            side=list(kit["lib"]["bits"](state.g[1][p]))
            assert len(side)==16
            for x in side:
                yes=[v for v in side if state.g[1][x]>>v&1]
                free=[v for v in side if v!=x and not (state.g[0][x]|state.g[1][x])>>v&1]
                if len(yes)>7 or len(yes)+len(free)<7:raise Impossible("strong row cardinality")
                if len(yes)==7 or len(yes)+len(free)==7:
                    for v in free:state.paint(x,v,int(len(yes)<7))
        after=tuple((tuple(row) for row in state.g)),tuple(bounds),len(state.blocks)
        if before==after:return bounds
    raise RuntimeError("saturation propagation did not reach a fixed point")


def callback(state,bounds,roots,profiles,classes,edges,pool,formula,thresholds,triples,strong_deficit=8,allow_four=False):
    profiles=list(profiles)
    def counter(lits,fixed):
        return fixed,len(lits),thresholds(lits),thresholds([-k for k in lits])
    def force(stat,target,guard=None):
        fixed,n,pos,neg=stat;target-=fixed
        prefix=[] if guard is None else [-guard]
        if not 0<=target<=n:formula.append(prefix);return
        if target<n:formula.append(prefix+[-pos[target]])
        if target:formula.append(prefix+[-neg[n-target]])
    for p in (0,1):
        current=strong_deficit[p] if isinstance(strong_deficit,tuple) else strong_deficit
        sides=[set(kit["lib"]["bits"](state.g[c][p])) for c in (0,1)]
        assert list(map(len,sides))==[14,16]
        if current==8:
            for x in sides[1]:
                unknown=[edges[x][v] for v in sorted(sides[1]-{x}) if not (state.g[0][x]|state.g[1][x])>>v&1]
                force(counter(unknown,sum(bool(state.g[1][x]>>v&1) for v in sides[1])),7)
        else:
            unknown=[edges[x][y] for x,y in combinations(sorted(sides[1]),2)
                     if not (state.g[0][x]|state.g[1][x])>>y&1]
            force(counter(unknown,sum(bool(state.g[1][x]>>y&1) for x,y in combinations(sorted(sides[1]),2))),64-current)
        unknown=[-edges[x][y] for x,y in combinations(sorted(sides[0]),2)
                 if not (state.g[0][x]|state.g[1][x])>>y&1]
        weak_edges=49-(13-current)
        force(counter(unknown,sum(bool(state.g[0][x]>>y&1) for x,y in combinations(sorted(sides[0]),2))),weak_edges)
        degree=counter([classes[x,8] for x in sorted(sides[1]) if (x,8) in classes],1)
        blocks=[]
        for c,vs in enumerate(sides):
            blocks.append(counter([k for k,(t,b) in triples.items() if b!=c and set(t)<=vs],
                                  sum(b!=c and set(t)<=vs for t,b in state.blocks.items())))
        for sel,prof in profiles:
            E=prof[8];assert E in ((8,20,26) if current==8 and not allow_four else (8,14,20,26))
            force(degree,1+E//2,sel)
            options=[h for r,e,h in table(((7,31-E),(8,E)),8,7,False)
                     if r[1]==1+E//2 and e==(weak_edges,64-current)]
            if not options:formula.append([-sel]);continue
            assert len(set(options))==1
            for stat,val in zip(blocks,options[0]):force(stat,val,sel)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path);parser.add_argument("--archive",type=Path,required=True)
    parser.add_argument("--slice",type=int,nargs=2,default=(0,1))
    parser.add_argument("--budget",type=int,default=4500);parser.add_argument("--indices",type=int,nargs="+")
    parser.add_argument("--reverse",action="store_true");parser.add_argument("--all",action="store_true")
    parser.add_argument("--sizes",type=int,nargs="+",choices=(8,20,26),default=[8,20,26])
    args=parser.parse_args()
    profiles={tuple([0]*7+[31-e,e,0,0]) for e in args.sizes}
    graphs=edge["shapes"](8,8,7);print("diagrams",len(graphs),flush=True)
    ids=list(args.indices or range(len(graphs)))[args.slice[0]::args.slice[1]]
    rows=json.loads(args.out.read_text()) if args.out.exists() else {}
    for i in reversed(ids) if args.reverse else ids:
        if str(i) in rows:continue
        try:
            state,bounds=kit["old"]["anchor"](31,graphs[i],8,8,False)
            bounds=saturate(state,[(max(7,a),min(8,b)) for a,b in bounds])
            rows[str(i)]=kit["host"]["solve"](state,bounds,"glucose4",args.budget,args.archive/f"g{i}",
                clique_cuts=True,maximal_links=4,tight_four=True,density_roots=2,
                maximum_codegree=7,codegree_roots=0 if args.all else 2,high_neighborhoods=True,
                profiles=profiles,profile_roots=2,profile_choice_callback=callback,diamond_degree_cuts="strict")
        except Impossible as err:rows[str(i)]=["propagation: "+str(err),0]
        args.out.write_text(json.dumps(rows,separators=(",",":"))+"\n")
    print(Counter(v[0] for v in rows.values()),flush=True)
