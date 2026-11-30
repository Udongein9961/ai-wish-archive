"""Fix an entire saturated strong side and its fourteen disjoint blue triples at population 8/23."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent
pair=runpy.run_path(str(HERE/"seven-perfect-pair31.py"))
kit=pair["kit"]
Impossible=pair["Impossible"]


def packings(adj,count=14):
    possible=[]
    for t in combinations(range(len(adj)),3):
        a,b,c=t
        if any(adj[x]>>y&1 for x,y in combinations(t,2)):continue
        mask=sum(1<<x for x in t)
        if (adj[a]|adj[b]|adj[c])==(((1<<len(adj))-1)^mask):possible.append(t)
    conflict=[sum(1<<i for i,s in enumerate(possible) if len(set(t)&set(s))>=2) for t in possible]
    def rec(available,k,chosen):
        if not k:
            yield tuple(sorted(chosen));return
        if available.bit_count()<k:return
        h=(available&-available).bit_length()-1
        yield from rec(available^(1<<h),k,chosen)
        yield from rec(available&~conflict[h],k-1,chosen+[possible[h]])
    return rec((1<<len(possible))-1,count,[])


def solve(adj,packing,budget,archive,types=None,target=(8,5,14,5)):
    population,high,internal,weak=target
    state=kit["lib"]["State"](31)
    for i in range(15):state.block((0,1+2*i,2+2*i),int(i<8))
    for u,v in combinations(range(16),2):state.paint(u+1,v+1,int(bool(adj[u]>>v&1)))
    for t in packing or ():state.block(tuple(x+1 for x in t),0)
    bounds=[(8,8)]+[(7,8)]*30
    if types is not None:
        for x,k in enumerate(types,1):
            if not k:raise Impossible("neither endpoint degree")
            if k!=3:bounds[x]=(7,7) if k==1 else (8,8)
    for _ in range(3):
        kit["support"](state,bounds,Impossible)
        other=pair["edge"]["pivot"]["tighten31"](state,bounds,Impossible)
        if other==bounds:break
        bounds=other
    def callback(s,bds,roots,profiles,classes,edges,pool,formula,thresholds,triples):
        def count(lits,known,target):
            need=target-known
            if not 0<=need<=len(lits):formula.append([]);return
            if need<len(lits):formula.append([-thresholds(lits)[need]])
            if need:formula.append([-thresholds([-k for k in lits])[len(lits)-need]])
        count([classes[v,8] for v in range(1,17) if (v,8) in classes],0,high)
        red=set(range(1,17))
        count([v for v,(t,c) in triples.items() if not c and set(t)<=red],
              sum(not c and set(t)<=red for t,c in s.blocks.items()),internal)
        blue=set(range(17,31))
        es=[-edges[x][y] for x,y in combinations(sorted(blue),2) if not (s.g[0][x]|s.g[1][x])>>y&1]
        count(es,sum(bool(s.g[0][x]>>y&1) for x,y in combinations(sorted(blue),2)),49-weak)
        count([v for v,(t,c) in triples.items() if c and set(t)<=blue],
              sum(c and set(t)<=blue for t,c in s.blocks.items()),28-internal)
    profile=tuple([0]*7+[31-population,population,0,0])
    return kit["host"]["solve"](state,bounds,"glucose4",budget,archive,
        clique_cuts=True,maximal_links=4,tight_four=True,density_roots=1,maximum_codegree=7,
        codegree_roots=1,high_neighborhoods=True,profiles=[profile],profile_roots=1,
        profile_choice_callback=callback,diamond_degree_cuts="strict")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("orbits",type=Path);cli.add_argument("out",type=Path)
    cli.add_argument("--archive",type=Path);cli.add_argument("--slice",type=int,nargs=2,default=(0,1))
    cli.add_argument("--budget",type=int,default=5000);cli.add_argument("--census",action="store_true")
    cli.add_argument("--whole",action="store_true");cli.add_argument("--seed",type=Path)
    cli.add_argument("--target-size",type=int,choices=(5,8,11,14,17,23),default=8)
    cli.add_argument("--classes",type=Path,help="split into the enumerated red degree-eight subsets of the side")
    z=cli.parse_args();rows={};parts=0
    reps=json.loads(z.orbits.read_text())["representatives"]
    pop=z.target_size
    high,internal,weak={5:(4,14,4),8:(5,14,5),11:(7,15,4),14:(8,15,5),
                        17:(10,16,4),23:(13,17,4)}[pop]
    local=pair["table"](((7,31-pop),(8,pop)),8,7,False)
    assert {h for r,e,h in local if r[1]==high and e==(49-weak,56)}=={(28-internal,internal)}
    lookup=None
    if z.seed:
        strong=runpy.run_path(str(HERE/"seven-perfect-strong31.py"))
        lookup=strong["catalogs"](json.loads(z.seed.read_text()))
    for i,(_,_,adj) in enumerate(reps):
        types=None
        if lookup is not None:
            types=[]
            for x in range(16):
                common=[v for v in range(16) if v!=(x^1) and adj[x]>>v&1]
                w=sum(1<<j for j,(a,b) in enumerate(combinations(common,2)) if adj[a]>>b&1)
                types.append(int(lookup[w]))
        if z.census:
            rows[i]=sum(1 for _ in packings(adj,internal));continue
        tagged=[(None,types)]
        if z.classes:
            info=json.loads(z.classes.read_text())[str(i)]
            assert info["adj"]==adj
            tagged=[(mask,[1+((mask>>x)&1) for x in range(16)]) for mask in info["masks"]]
        for mask,known in tagged:
            for j,packing in enumerate([None] if z.whole else packings(adj,internal)):
                active=parts%z.slice[1]==z.slice[0];parts+=1
                if not active:continue
                key=f"{i}-{j}" if mask is None else f"{i}-{mask}-{j}"
                try:rows[key]=solve(adj,packing,z.budget,z.archive/key,known,(pop,high,internal,weak))
                except Impossible as e:rows[key]=["propagation: "+str(e),0]
                z.out.write_text(json.dumps(rows,separators=(",",":"))+"\n")
    z.out.write_text(json.dumps(rows,separators=(",",":"))+"\n")
    print(sum(rows.values()) if z.census else Counter(v[0] for v in rows.values()),flush=True)
