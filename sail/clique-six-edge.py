"""A red six-clique observed from one high-degree edge, with its opposite observers labeled."""
import argparse
import json
import runpy
from itertools import combinations,combinations_with_replacement,permutations
from pathlib import Path

here=Path(__file__).parent
host=runpy.run_path(str(here/"core-extension-sat.py"))
lib=host["lib"]
edge_lib=runpy.run_path(str(here/"edge-codegree-nine.py"))


def cases(first,second):
    # Masks on A for each member of H; complementary graph on H is blue.
    for k in range(5,second+1):
        remaining=33+k-2*(first+second)-6
        h=k-5
        if remaining<0:
            continue
        if remaining==0:
            for blue in range(h//2+1):
                if h==4 and blue==0: continue
                yield k,(0,)*h,tuple((2*j,2*j+1) for j in range(blue))
        elif remaining==1:
            for size in range(min(4,h)+1):
                masks=tuple(1<<i if i<size else 0 for i in range(h))
                pairs=list(combinations(range(h),2))
                group=[p for p in permutations(range(h)) if all((i<size)==(p[i]<size) for i in range(h))]
                for code in range(1<<len(pairs)):
                    blue=tuple(pair for j,pair in enumerate(pairs) if code>>j&1)
                    if any(tuple(sorted(tuple(sorted((p[a],p[b]))) for a,b in blue))<blue for p in group):
                        continue
                    yield k,masks,blue
        elif h<=3:
            for masks in combinations_with_replacement((i for i in range(16) if i.bit_count()<=2),h):
                if any(sum(mask>>a&1 for mask in masks)>remaining for a in range(4)):
                    continue
                group=[]
                canonical=True
                for p in permutations(range(4)):
                    moved=tuple(sum((mask>>a&1)<<p[a] for a in range(4)) for mask in masks)
                    if tuple(sorted(moved))<masks:
                        canonical=False
                        break
                    group.extend(q for q in permutations(range(h)) if all(moved[i]==masks[q[i]] for i in range(h)))
                if not canonical: continue
                pairs=list(combinations(range(h),2))
                for code in range(1<<len(pairs)):
                    blue=tuple(pair for j,pair in enumerate(pairs) if code>>j&1)
                    if any(tuple(sorted(tuple(sorted((p[a],p[b]))) for a,b in blue))<blue for p in group):
                        continue
                    if any((masks[a]&masks[b]).bit_count()>=2 for a,b in pairs if (a,b) not in blue):
                        continue
                    if h==3 and not blue and masks[0]&masks[1]&masks[2]:
                        continue
                    yield k,masks,blue
        else:
            raise ValueError((k,h,remaining))


def mate_covers(first,second,k,masks,blue):
    h=len(masks)
    pairs=list(combinations(range(4),2))
    red=[e for e in combinations(range(h),2) if e not in blue]
    assert h<=3
    total=33+k-2*(first+second)
    assert 6<=total<=7
    actions=[]
    for a in permutations(range(4)):
        pmap=[pairs.index(tuple(sorted((a[i],a[j])))) for i,j in pairs]+list(range(6,total))
        for b in permutations(range(h)):
            if any(masks[b[i]]!=sum((masks[i]>>v&1)<<a[v] for v in range(4)) for i in range(h)):
                continue
            new=[tuple(sorted((b[i],b[j]))) for i,j in red]
            if sorted(new)!=red: continue
            actions.append((pmap,[new.index(e) for e in red]))
    for label in permutations(range(total),len(red)):
        if min(tuple(pmap[label[j]] for j in im) for pmap,im in actions)==label:
            yield tuple(zip(red,label))


def anchor(first,second,k,masks,blue_edges,bare=False,cover=()):
    n=33
    m=k-1
    size_h=len(masks)
    A=range(3,7)
    H=range(7,7+size_h)
    assert size_h==m-4
    state=lib["State"](n)
    state.block((0,1,2),1)
    for i in range(m):
        state.block((0,3+i,3+m+i),1)
        state.block((1,3+i,3+2*m+i),1)
    base=3+3*m
    swaps=[]
    for x,d in enumerate((first,second)):
        start=base
        for _ in range(d-k):
            state.block((x,base,base+1),1)
            if base>start:
                p=list(range(n))
                p[base-2:base+2]=[base,base+1,base-2,base-1]
                swaps.append(p)
            base+=2
        for q in range(n):
            if q!=x and not state.g[1][x]>>q&1:
                state.paint(x,q,0)
    for j,(a,b) in enumerate(combinations(A,2)):
        state.block((a,b,base+j),1)
    cap=n-base-6
    selected=[]
    for i,v in enumerate(H):
        for j,a in enumerate(A):
            color=masks[i]>>j&1
            state.paint(v,a,color)
            if color and cap==1: state.block((v,a,base+6),1)
            if color and cap>1 and all(i==u or j==b or masks[i]>>b&1 or masks[u]>>j&1
                                     for u,b in selected):
                if len(selected)>=cap: raise lib["Impossible"]("observer capacity")
                state.block((v,a,base+6+len(selected)),1)
                selected.append((i,j))
    for a,b in combinations(range(size_h),2):
        state.paint(7+a,7+b,int((a,b) not in blue_edges))
    for (a,b),j in cover:
        state.block((7+a,7+b,base+j),1)
    bounds=[(first,first),(second,second),(6,10)]+[(6,min(10,27-2*first))]*4+[(6,10)]*(n-7)
    # If first=9 and a has degree ten this uses the reversed endpoint
    # inequality 2*10+9<=27; exclude that possibility as well.
    if first==9: bounds[3:7]=[(6,9)]*4
    if first==9 and second<9: bounds[3:7]=[(6,8)]*4
    if bare: bounds=[(first,first),(second,second)]+[(6,10)]*(n-2)
    state.propagate(bounds)
    return state,bounds,swaps


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--pair",nargs=2,type=int,action="append")
    cli.add_argument("--budget",type=int,default=50000)
    cli.add_argument("--solver",default="cadical195")
    cli.add_argument("--sym",action="store_true")
    cli.add_argument("--overlap",action="store_true",help="two red six-cliques sharing exactly the observed edge")
    cli.add_argument("--bare",action="store_true",help="omit clique caps and the clique endpoint degree refinements")
    cli.add_argument("--cover",action="store_true",help="quotient the mates of red pairs within at most three extra common neighbors")
    cli.add_argument("--indices",type=int,nargs="+")
    cli.add_argument("--out",type=Path)
    cli.add_argument("--proof-root",type=Path)
    a=cli.parse_args()
    results={}
    for first,second in ([(9,9)] if a.overlap else a.pair or ((10,6),(10,7),(9,9))):
        shapes=[(9,(0,0,0,0),())] if a.overlap else cases(first,second)
        for i,(k,masks,blue) in enumerate(shapes):
            if a.indices is not None and i not in a.indices: continue
            covers=mate_covers(first,second,k,masks,blue) if a.cover else [()]
            for j,cover in enumerate(covers):
                key="overlap-two" if a.overlap else f"d{first}-{second}-k{k}-g{i}"
                if a.cover: key+=f"-w{j}"
                try:
                    state,bounds,swaps=anchor(first,second,k,masks,blue,a.bare,cover)
                    perms=swaps+edge_lib["free_transpositions"](state,bounds) if a.sym else ()
                    path=a.proof_root/key if a.proof_root else None
                    result=host["solve"](state,bounds,a.solver,a.budget,path,clique_cuts=not a.bare,symmetries=perms)
                except lib["Impossible"] as err:
                    result=("fixed contradiction",str(err))
                print(key,result,flush=True)
                results[key]=result
                if a.out: a.out.write_text(json.dumps(results),encoding="ascii")
