"""Cover a pair with eight common neighbors using the order-31 universal-degree restriction."""
import argparse
from collections import Counter
from itertools import combinations,permutations
import json
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent
kit=runpy.run_path(str(HERE/"near-clique-edge.py"))
pivot=runpy.run_path(str(HERE/"diamond-pivot.py"))

def shapes(a,b,k=8):
    observers=31+k-2*(a+b)
    if observers<0:return []
    constrain=max(a,b)>=9 or min(a,b)>=8
    return [g for g in kit["shapes"](k-1,False,observers)
            if (not constrain or all((g[u]&g[v]).bit_count()<=1 for u,v in combinations(range(len(g)),2) if g[u]>>v&1))
            and kit["spect"]["matching_cover"](g,observers)]


def symmetry(state,bounds,g,a,b,partition,hub):
    n=state.n;m=len(g);base=3+3*m+2*(a+b-2*m-2)
    if partition is None:partition=[[e] for e in kit["old"]["edge_labels"](g)[0]]
    labels={frozenset(group):j for j,group in enumerate(partition)}
    def preserves(p):
        if any(bounds[i]!=bounds[j] for i,j in enumerate(p)):return False
        if any(bool(adj[i]>>j&1)!=bool(adj[p[i]]>>p[j]&1)
               for adj in state.g for i,j in combinations(range(n),2)):return False
        if any(state.blocks.get(tuple(sorted(p[x] for x in t)))!=c for t,c in state.blocks.items()):return False
        for (u,v,c),mask in state.forbidden.items():
            x,y=sorted((p[u],p[v]))
            image=state.forbidden.get((x,y,c),0)
            if any(not (image>>p[w]&1) for w in kit["lib"]["bits"](mask)):return False
        return True
    result=[p for p in kit["old"]["free_transpositions"](state,bounds) if (not hub or p[0]==0) and preserves(p)]
    for order in permutations(range(m)):
        if all(i==j for i,j in enumerate(order)):continue
        if any(bool(g[i]>>j&1)!=bool(g[order[i]]>>order[j]&1) for i,j in combinations(range(m),2)):continue
        perm=list(range(n))
        for i,j in enumerate(order):
            for shift in (3,3+m,3+2*m):perm[shift+i]=shift+j
        for group,i in labels.items():
            image=frozenset(tuple(sorted((order[u],order[v]))) for u,v in group)
            if image not in labels:break
            perm[base+i]=base+labels[image]
        else:
            if preserves(perm):result.append(perm)
    if a==b and not hub:
        perm=list(range(n));perm[0],perm[1]=1,0
        for i in range(m):
            x,y=3+m+i,3+2*m+i;perm[x],perm[y]=y,x
        extra=2*(a-m-1)
        for i in range(extra):
            x=3+3*m+i;y=x+extra;perm[x],perm[y]=y,x
        if preserves(perm):result.append(perm)
    assert all(preserves(p) for p in result)
    return result


def equal_eight_rows(state,bounds,fixed,assign,edges,triples,pool,formula,thresholds,force_count):
    hall=runpy.run_path(str(HERE/"diamond-signature-hall.py"))["signature_hall"]
    hall(state,range(fixed),edges,triples,pool,formula)
    for x in range(fixed):
        d=bounds[x][0]
        for color,own in ((1,d),(0,15-d)):
            if own<8:continue
            sign=1 if color else -1
            side=list(kit["lib"]["bits"](state.g[color][x]))
            for y in side:
                if y<fixed and own==8 and (bounds[y][0] if color else 15-bounds[y][0])==8:continue
                accept=assign.get((y,8 if color else 7)) if y>=fixed and own==8 else None
                known=sum(bool(state.g[color][y]>>v&1) for v in side if v!=y)
                variables=[sign*edges[y][v] for v in side if v!=y and not ((state.g[0][y]|state.g[1][y])>>v&1)]
                if known+len(variables)<8:continue
                guard=[accept] if accept is not None else []
                if known<8:guard.append(-thresholds(variables)[7-known])
                formula.append(guard)


def solve_host(g,a,b,partition,budget,path,maxcap=8,all_edges=False,profiles=None,hub=False,strict=False,lex=False,equal_only=False,companions=None,dense=False,exact=None,focus=None):
    try:
        state,bounds=kit["old"]["anchor"](31,g,a,b,False,partition=partition)
        density_model=runpy.run_path(str(HERE/"maximum-seven-dense-edge.py")) if dense else None
        if exact==0:density_model["complete_zero"](state,g)
        for _ in range(3):
            kit["support"](state,bounds,kit["lib"]["Impossible"])
            other=pivot["tighten31"](state,bounds,kit["lib"]["Impossible"])
            if bounds==other:break
            bounds=other
        def marked(*args):
            if equal_only:equal_eight_rows(*args)
            if companions:companion_cuts(companions,*args)
        return kit["host"]["solve"](state,bounds,"glucose4",budget,path,
            clique_cuts=True,maximal_links=4,tight_four=True,density_roots=2,
            maximum_codegree=maxcap,codegree_roots=0 if all_edges else 2,high_neighborhoods=True,
            profiles=profiles,profile_roots=2,profile_choice_callback=(
                density_model["make"](g,exact) if dense else seven_hub if hub else None),
            diamond_degree_cuts="strict" if strict else False,
            coverage_roots=focus,
            profile_callback=marked if equal_only or companions else None,
            symmetries=symmetry(state,bounds,g,a,b,partition,hub or dense) if lex else ())
    except kit["lib"]["Impossible"] as err:return ["propagation: "+str(err),0]


seven_hub=runpy.run_path(str(HERE/"maximum-seven-incidences.py"))["impose"]
companion_cuts=runpy.run_path(str(HERE/"maximum-eight-companions.py"))["cuts"]

def mate_prefix(part,edges):
    return tuple(tuple(e for e in block if e in edges) for block in part if any(e in edges for e in block))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("a",type=int);p.add_argument("b",type=int)
    p.add_argument("out",type=Path);p.add_argument("--slice",type=int,nargs=2,default=(0,1))
    p.add_argument("--budget",type=int,default=18000);p.add_argument("--archive",type=Path)
    p.add_argument("--solve",action="store_true");p.add_argument("--indices",type=int,nargs="+")
    p.add_argument("--index-file",type=Path);p.add_argument("--partitions",action="store_true")
    p.add_argument("--depth",type=int);p.add_argument("--reverse",action="store_true")
    p.add_argument("--part-slice",type=int,nargs=2,default=(0,1))
    p.add_argument("--parent-depth",type=int);p.add_argument("--parent-ids",type=int,nargs="+")
    p.add_argument("--global-maximum",type=int,choices=(7,8),default=8)
    p.add_argument("--all-codegrees",action="store_true");p.add_argument("--profiles",action="store_true")
    p.add_argument("--degree",type=int,default=8);p.add_argument("--hub",action="store_true")
    p.add_argument("--strict-diamonds",action="store_true");p.add_argument("--symmetry",action="store_true")
    p.add_argument("--equal-eight",action="store_true");p.add_argument("--companion-seed",type=Path)
    p.add_argument("--dense-hub",action="store_true");p.add_argument("--root-deficit",type=int,choices=range(6))
    p.add_argument("--covered-roots",type=int,nargs="+");z=p.parse_args()
    if z.covered_roots:assert not z.equal_eight and not z.companion_seed
    if z.root_deficit is not None:assert z.dense_hub
    if z.dense_hub:assert z.global_maximum==z.degree==z.a==7 and z.b in (7,8) and z.profiles and not z.hub
    if z.equal_eight:assert z.profiles and z.a==z.b==z.degree==8
    if z.strict_diamonds:assert z.profiles
    companions=None
    if z.companion_seed:
        assert z.equal_eight
        seed=json.loads(z.companion_seed.read_text())
        assert all(not row["pending"] for key,row in seed.items() if key.startswith("8/") and key!="8/8,8")
        companions=[shapes(8,8)[i] for i in seed["8/8,8"]["pending"]];assert companions
    if z.hub:assert z.global_maximum==z.degree==z.a==7 and z.b in (7,8) and z.profiles
    assert 7<=z.a<=z.b<=10 and z.degree<=min(z.a,z.global_maximum)
    populations=None
    if z.profiles:
        tag="conditional-31-maximum-seven.json" if z.global_maximum==7 else "high-root31-degree-sample.json"
        ps=json.loads((HERE/tag).read_text())["signedProfiles"]
        populations={tuple(row.get(str(15-d if flip else d),0) for d in range(11)) for row in ps for flip in (0,1)}
        if z.root_deficit is not None:
            caps=runpy.run_path(str(HERE/"maximum-seven-local.py"))["density_caps"]()
            populations={p for p in populations if caps(p)>=z.root_deficit}
    gs=shapes(z.a,z.b,z.degree);print("shape count",len(gs),flush=True)
    if not z.solve:z.out.write_text(json.dumps(gs,separators=(",",":"))+"\n")
    else:
        result={}
        ids=json.loads(z.index_file.read_text()) if z.index_file else z.indices or range(len(gs))
        use=ids[z.slice[0]::z.slice[1]]
        for i in reversed(use) if z.reverse else use:
            parts=kit["old"]["assignments"](gs[i],31+z.degree-2*(z.a+z.b),z.depth) if z.partitions else [None]
            parent_edges=parents=None
            if z.parent_depth is not None:
                assert z.partitions and z.parent_ids and (z.depth is None or z.parent_depth<z.depth)
                selected,tail,_=kit["old"]["edge_labels"](gs[i]);parent_edges=set(selected+tail[:z.parent_depth])
                parents={p for idx,p in enumerate(kit["old"]["assignments"](gs[i],31+z.degree-2*(z.a+z.b),z.parent_depth))
                         if idx in z.parent_ids}
            for j,part in enumerate(parts):
                if j%z.part_slice[1]!=z.part_slice[0]:continue
                if parents is not None and mate_prefix(part,parent_edges) not in parents:continue
                key=f"{i}-{j}" if z.partitions else i
                result[key]=solve_host(gs[i],z.a,z.b,part,z.budget,z.archive/f"g{key}" if z.archive else None,
                                       z.global_maximum,z.all_codegrees,populations,z.hub,z.strict_diamonds,z.symmetry,z.equal_eight,companions,z.dense_hub,z.root_deficit,z.covered_roots)
                z.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
        print(len(result),Counter(v[0] for v in result.values()),flush=True)
