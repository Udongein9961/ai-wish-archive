"""Classify the four induced matchings on the free points of a fourteen-edge six-set."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent
kit=runpy.run_path(str(HERE/"rooted-core-orders.py"))


@lru_cache(None)
def matches(sig,points,bit):
    if not points:
        return ((),)
    first=points[0]
    return tuple(((first,v),)+tail for j,v in enumerate(points[1:],1)
                 if sig[first]&sig[v]==bit
                 for tail in matches(sig,points[1:j]+points[j+1:],bit))


def normalize(sig,edges):
    adj=[[-1]*4 for _ in sig]
    for i,u,v in edges:
        assert adj[u][i]==adj[v][i]==-1
        adj[u][i]=v
        adj[v][i]=u
    remaining=set(range(len(sig)))
    parts=[]
    while remaining:
        def label(start):
            ordering=[start];indices={start:0};code=[]
            for u in ordering:
                links=[]
                for v in adj[u]:
                    if v>=0 and v not in indices:
                        indices[v]=len(ordering);ordering.append(v)
                    links.append(indices[v] if v>=0 else -1)
                code.append((sig[u],*links))
            return tuple(code),ordering
        first=min(remaining)
        _,vertices=label(first)
        part=min(label(v) for v in vertices)
        parts.append(part);remaining.difference_update(vertices)
    order=[u for _,component in sorted(parts) for u in component]
    order.sort(key=lambda u:sig[u])
    ids={u:i for i,u in enumerate(order)}
    return tuple(sorted((i,min(ids[u],ids[v]),max(ids[u],ids[v])) for i,u,v in edges))


def graphs(sig, roots=(0,1,2,3)):
    choices={}
    for i in roots:
        bit=1<<i
        choices[i]=matches(sig,tuple(j for j,m in enumerate(sig) if m&bit),bit)
    states={()}
    for i in sorted(roots,key=lambda j:len(choices[j])):
        states={normalize(sig,state+tuple((i,u,v) for u,v in matching))
                for state in states for matching in choices[i]}
    return sorted(states)


def endpoint_words(sig,edges,allowed,n=31):
    # Each root-block edge requires its two ends to lie outside a common
    # red neighborhood of either exceptional endpoint.
    size=len(sig);full=(1<<size)-1
    indep=[0]
    graph=[0]*size
    for _,u,v in edges:
        graph[u]|=1<<v;graph[v]|=1<<u
    for u,row in enumerate(graph):
        indep += [m|(1<<u) for m in indep if not m&row]
    # Local existence only. The full host can test the optional marked mates.
    max_endpoint=max(b for a,b in allowed)
    ds={m:tuple(a for a in range(6,max_endpoint+1) if 0<=2*(a-4)-m.bit_count()<=4)
        for m in indep}
    tri={t:sum(1<<u for u,s in enumerate(sig) if s==t) for t in (7,11,13,14)}
    indep=[m for m in indep if ds[m] and all((m&v).bit_count()<=1 for v in tri.values())]
    for x in indep:
        for y in indep:
            u=(full^(x|y)).bit_count()
            if u>(2 if n==31 else 3):continue
            for a in ds[x]:
                if any((a,b) in allowed and b+u<=(n-1)//2-6 for b in ds[y]):
                    return True
    return False


def attempt(sig,edges,allowed,solver,budget,proof=None,n=31):
    rootds=[5+sum(m>>i&1 for m in sig)//2 for i in range(4)]
    interval=(6,9) if n==31 else (min(a for a,b in allowed),max(b for a,b in allowed))
    bounds=[(d,d) for d in rootds]+[interval]*2+[((n-1)//2-10,10)]*(n-6)
    state=kit["base"]["instance"](4,sig,n)
    try:
        for i,u,v in edges:
            state.block((i,20+u,20+v),1)
        for side in (4,5):
            for j in range(6,20):
                if any(side in tri and j in tri for tri in state.blocks):
                    continue
                pair=next(tri for tri in state.blocks if j in tri and all(z<6 or z==j for z in tri))
                if 4 not in pair and 5 not in pair:
                    state.paint(side,j,0)
        kit["support"](state,bounds,kit["lib"]["Impossible"])
        return kit["host"]["solve"](state,bounds,solver,budget,certificate=proof,
            neighborhoods=True,clique_cuts=True,maximal_links=4,tight_four=True,maximum_codegree=8 if n==31 else 9,codegree_roots=4)
    except kit["lib"]["Impossible"] as err:
        return ("propagation: "+str(err),0)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("out",type=Path)
    p.add_argument("--indices",nargs="+",type=int);p.add_argument("--slice",nargs=2,type=int,default=(0,1))
    p.add_argument("--survivors",action="store_true");p.add_argument("--solve",action="store_true")
    p.add_argument("--budget",type=int,default=10000);p.add_argument("--solver",default="cadical195")
    p.add_argument("--proof-root",type=Path);p.add_argument("--num-eights",type=int)
    args=p.parse_args()
    sigs=json.loads((HERE/"universal-31-4.json").read_text())["signatures"]
    old=json.loads((HERE/"near14-endpoints31.json").read_text())
    resolved={}
    if args.survivors:
        for j in (0,1):resolved.update(json.loads((HERE/f"universal-31-4-search-{j}.json").read_text()))
    results={}
    assigned=args.indices or range(len(sigs))
    if args.num_eights is not None:
        assigned=[i for i in assigned if sum(sum(m>>j&1 for m in sigs[i])==6 for j in range(4))==args.num_eights]
    for i in assigned[args.slice[0]::args.slice[1]]:
        if resolved.get(str(i),["UNKNOWN"])[0]!="UNKNOWN":continue
        allowed={tuple(map(int,k)) for k in old[str(i)] if k not in ("58","59","66")}
        if not allowed:continue
        sig=tuple(sigs[i]);allgraphs=graphs(sig);table={}
        for j,g in enumerate(allgraphs):
            if not endpoint_words(sig,g,allowed):
                table[j]=["endpoint cover",0]
            elif args.solve:
                path=args.proof_root/f"g{i}-{j}" if args.proof_root else None
                table[j]=attempt(sig,g,allowed,args.solver,args.budget,path)
            else:table[j]=["open",0]
        results[i]=[len(allgraphs),table]
        args.out.write_text(json.dumps(results,separators=(",",":"))+"\n")
        if i%25==0 or args.indices:print(i,len(allgraphs),Counter(v[0] for v in table.values()),flush=True)
        matches.cache_clear()
    print("signatures",len(results),"graphs",sum(v[0] for v in results.values()),flush=True)
