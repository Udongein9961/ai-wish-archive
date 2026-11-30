"""Cover edge codegree cases by fixing the internal common-neighbor graph up to isomorphism."""
from itertools import combinations
from pathlib import Path
import argparse
import json
import runpy

here=Path(__file__).parent
spect=runpy.run_path(str(here/"edge-common-spectrum.py"))
host=runpy.run_path(str(here/"core-extension-sat.py"))
lib=host["lib"]


def edge_labels(g):
    red_edges=[pair for pair in combinations(range(len(g)),2) if g[pair[0]]>>pair[1]&1]
    def conflict(p,q):
        a,b=p
        c,d=q
        return (len({a,b,c,d})<4 or (g[a]&g[b])&((1<<c)|(1<<d))
                or (g[c]&g[d])&((1<<a)|(1<<b)))
    conflicts={e:{f for f in red_edges if conflict(e,f)} for e in red_edges}
    order=sorted(red_edges,key=lambda e:-len(conflicts[e]))
    selected=[]
    for e in order:
        if all(f in conflicts[e] for f in selected): selected.append(e)
    return selected,[e for e in order if e not in selected],conflicts


def assignments(g,capacity,depth=None):
    selected,tail,conflicts=edge_labels(g)
    if len(selected)>capacity: return
    partition=[[e] for e in selected]
    if depth is not None: tail=tail[:depth]
    def visit(i):
        if i==len(tail):
            yield tuple(tuple(block) for block in partition)
            return
        e=tail[i]
        for block in partition:
            if conflicts[e].isdisjoint(block):
                block.append(e)
                yield from visit(i+1)
                block.pop()
        if len(partition)<capacity:
            partition.append([e])
            yield from visit(i+1)
            partition.pop()
    yield from visit(0)


def anchor(n,g,first,second,propagate=True,partition=None):
    state=lib["State"](n)
    state.block((0,1,2),1)
    m=len(g)
    for i in range(m):
        state.block((0,3+i,3+m+i),1)
        state.block((1,3+i,3+2*m+i),1)
    base=3+3*m
    for x,d in enumerate((first,second)):
        assert d>=m+1
        for _ in range(d-m-1):
            state.block((x,base,base+1),1)
            base+=2
        for v in range(n):
            if v!=x and not state.g[1][x]>>v&1:
                state.paint(x,v,0)
    for a,b in combinations(range(m),2):
        red=g[a]>>b&1
        state.paint(3+a,3+b,red)
    # Normalize distinct free opposite observers for a clique of mutually
    # incompatible edges. This uses only a relabeling of those observers.
    if partition is None:
        selected,_,_=edge_labels(g)
        partition=[[p] for p in selected]
    for j,group in enumerate(partition):
        if base+j>=n: raise lib["Impossible"]("observer capacity")
        for a,b in group:
            state.block((3+a,3+b,base+j),1)
    bounds=[(first,first),(second,second)]+[((n-1)//2-10,10)]*(n-2)
    if propagate:
        state.propagate(bounds)
    return state,bounds


def free_transpositions(state,bounds):
    # Group points whose interchange preserves every marked block and pair
    # color; adjacent transpositions suffice for each class of twins.
    permutations=[]
    n=state.n
    for v in range(n):
        for u in range(v-1,-1,-1):
            if bounds[u]!=bounds[v] or any((g[u]^g[v])&~((1<<u)|(1<<v)) for g in state.g):
                continue
            perm=list(range(n))
            perm[u],perm[v]=v,u
            if all(state.blocks.get(tuple(sorted(perm[i] for i in t)))==c for t,c in state.blocks.items()):
                permutations.append(perm)
                break
    return permutations


def strengthen(state,bounds,cap):
    """Propagate the established pair cap and the perfect matching on four common neighbors."""
    n=state.n
    while True:
        state.propagate(bounds)
        for c in (0,1):
            g=state.g[c]
            for a,b in combinations(range(n),2):
                if not g[a]>>b&1: continue
                shared=g[a]&g[b]
                if shared.bit_count()>cap:
                    raise lib["Impossible"]("global pair codegree cap")
                if shared.bit_count()==cap:
                    for x,y in ((a,b),(b,a)):
                        for w in lib["bits"](g[x]&~(shared|(1<<y))):
                            state.paint(y,w,1-c)
                for v in lib["bits"](shared&~((1<<(b+1))-1)):
                    triangle=(a,b,v)
                    common=shared&g[v]
                    count=common.bit_count()
                    if count>4: raise lib["Impossible"]("global triangle cap")
                    if count<3: continue
                    for u in lib["bits"](common):
                        own=common&g[u]
                        if own.bit_count()>1: raise lib["Impossible"]("four-clique cap")
                        possible=common&~(state.g[1-c][u]|(1<<u))
                        if own:
                            for w in lib["bits"](possible&~own): state.paint(u,w,1-c)
                        elif count==4:
                            if not possible: raise lib["Impossible"]("four-neighbor perfect matching")
                            if possible.bit_count()==1: state.paint(u,possible.bit_length()-1,c)
                    if count==4:
                        for j,w in enumerate(triangle):
                            for u in lib["bits"](g[triangle[(j+1)%3]]&g[triangle[(j+2)%3]]&
                                                 ~(common|(1<<w))):
                                state.paint(w,u,1-c)
        if not state.changed: return


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("n",type=int,choices=(31,33))
    cli.add_argument("--codegree",type=int,choices=range(1,10),default=9)
    cli.add_argument("--first",type=int,choices=range(5,11),default=9)
    cli.add_argument("--second",type=int,choices=range(5,11),default=9)
    cli.add_argument("--indices",type=int,nargs="+")
    cli.add_argument("--retry",type=Path,help="test only UNKNOWN indices from a completed earlier pass")
    cli.add_argument("--slice",type=int,nargs=2)
    cli.add_argument("--budget",type=int,default=10000)
    cli.add_argument("--solver",default="cadical195")
    cli.add_argument("--out",type=Path)
    cli.add_argument("--proof-root",type=Path)
    cli.add_argument("--sym",action="store_true")
    cli.add_argument("--tight",action="store_true",help="use the independently established cap eight")
    cli.add_argument("--density",action="store_true",help="guard all six-set density limits at both endpoints")
    a=cli.parse_args()
    retry={int(i) for i,row in json.loads(a.retry.read_text()).items() if row[0]=="UNKNOWN"} if a.retry else None
    assert a.codegree<=min(a.first,a.second)
    graphs=[g for g in spect["order_shapes"](a.n) if len(g)==a.codegree-1 and
            spect["matching_cover"](g,a.n+a.codegree-2*(a.first+a.second))]
    results={}
    for i,g in enumerate(graphs):
        if a.indices is not None and i not in a.indices: continue
        if retry is not None and i not in retry: continue
        if a.slice and i%a.slice[1]!=a.slice[0]: continue
        key=f"n{a.n}-k{a.codegree}-d{a.first}-{a.second}-g{i}"
        try:
            state,bounds=anchor(a.n,g,a.first,a.second)
            if a.tight: strengthen(state,bounds,8)
            dest=a.proof_root/key if a.proof_root else None
            perms=free_transpositions(state,bounds) if a.sym else ()
            result=host["solve"](state,bounds,a.solver,a.budget,dest,maximal_links=3,
                                 symmetries=perms,density_roots=2 if a.density else 0)
        except lib["Impossible"] as reason:
            result=("fixed contradiction",str(reason))
        print(key,result,flush=True)
        results[i]=result
        if a.out: a.out.write_text(json.dumps(results,sort_keys=True),encoding="utf-8")
