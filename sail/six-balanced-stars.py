"""Classify the twelve free signatures of a red six-clique in a balanced STS(33)."""
from collections import Counter
from functools import lru_cache
from itertools import combinations,permutations
from pathlib import Path
import argparse
import json
import runpy


@lru_cache(None)
def maps(width):
    return [tuple(sum(((m>>p[j])&1)<<j for j in range(width)) for m in range(1<<width))
            for p in permutations(range(width))]


def canonical(signatures,width):
    return min(tuple(sorted(table[x] for x in signatures)) for table in maps(width))


@lru_cache(None)
def equal_degree_maps(degrees):
    # Retain the nonincreasing row sums, quotienting by every permutation
    # within equal-degree classes.
    width=len(degrees)
    return [table for p,table in zip(permutations(range(width)),maps(width))
            if tuple(degrees[j] for j in p)==degrees]


def degree_families(n):
    sieve=runpy.run_path(str(Path(__file__).with_name("core-extension-sieve.py")))
    profiles=sieve["degree_profiles"](n)
    from itertools import combinations_with_replacement
    allowed=[]
    for ordered in combinations_with_replacement(range(5 if n==31 else 6,11),6):
        ds=ordered[::-1]
        if 2*(ds[0]-5)+ds[1]-5>n-21 or ds.count(5)>2:
            continue
        need=Counter(ds)
        if any(all(row[d]>=count for d,count in need.items()) for row in profiles):
            allowed.append(ds)
    return allowed


def different_degrees(n,families,last=6,free_points=None,triple_cap=2):
    width_states={():{(0,)*(n-21 if free_points is None else free_points)}}
    sizes=[]
    for width in range(1,last+1):
        bit=1<<(width-1)
        new={}
        for ds in sorted({family[:width] for family in families}):
            states=set()
            transforms=equal_degree_maps(ds)
            tests=[(bit+(1<<j),min(ds[-1],ds[j])-5) for j in range(width-1)]
            tests.extend((bit+sum(1<<j for j in ss),cap) for k,cap in ((3,triple_cap),(4,1),(5,0))
                         for ss in combinations(range(width-1),k-1))
            for old in width_states.get(ds[:-1],()):
                groups=tuple(sorted(Counter(old).items()))
                for counts in distributions(groups,2*(ds[-1]-5)):
                    proposed=tuple(m for (m,f),a in zip(groups,counts) for _ in range(f-a))+tuple(
                        m|bit for (m,f),a in zip(groups,counts) for _ in range(a))
                    if any(sum(x&q==q for x in proposed)>cap for q,cap in tests):
                        continue
                    if not all(pairable(proposed,1<<j) for j in range(width)):
                        continue
                    states.add(min(tuple(sorted(table[x] for x in proposed)) for table in transforms))
            if states:
                new[ds]=states
        width_states=new
        size=sum(map(len,new.values()))
        sizes.append(size)
        print(n,"coordinates",width,"degree tuples",len(new),"signature histograms",size,flush=True)
    return sorted(s for ds in width_states for s in width_states[ds]),sizes


def distributions(groups,left,which=0):
    if which==len(groups):
        if not left:
            yield ()
        return
    _,freq=groups[which]
    for amt in range(min(left,freq)+1):
        for tail in distributions(groups,left-amt,which+1):
            yield (amt,*tail)


def pairable(signatures,bit):
    def pair(rest):
        if not rest:
            return True
        return any(rest[0]&rest[i]==bit and pair(rest[1:i]+rest[i+1:])
                   for i in range(1,len(rest)))
    return pair(tuple(x for x in signatures if x&bit))


def classify():
    states={(0,)*12}
    sizes=[]
    for width in range(1,7):
        bit=1<<(width-1)
        tests=[(bit+sum(1<<p for p in ss),cap) for size,cap in ((2,3),(3,2),(4,1),(5,0))
               for ss in combinations(range(width-1),size-1)]
        next_level=set()
        for old in states:
            groups=tuple(sorted(Counter(old).items()))
            for counts in distributions(groups,6):
                proposed=tuple(m for (m,f),a in zip(groups,counts) for _ in range(f-a))+tuple(
                    m|bit for (m,f),a in zip(groups,counts) for _ in range(a))
                if any(sum(x&q==q for x in proposed)>cap for q,cap in tests):
                    continue
                if not all(pairable(proposed,1<<p) for p in range(width)):
                    continue
                next_level.add(canonical(proposed,width))
        states=next_level
        sizes.append(len(states))
        print("labeled clique coordinates taken up to permutation",width,"orbits",len(states),flush=True)
    return sorted(states),sizes


@lru_cache(None)
def host_tools():
    return runpy.run_path(str(Path(__file__).with_name("core-extension-sat.py")))


@lru_cache(None)
def available_profiles(n,ds):
    freq=Counter(ds)
    profiles=tuple(sorted(p for p in host_tools()["lib"]["degree_profiles"](n) if all(p[d]>=v for d,v in freq.items())))
    assert profiles
    return profiles


@lru_cache(None)
def outside_bounds(n,ds):
    profiles=available_profiles(n,ds)
    freq=Counter(ds)
    remain=[d for d in range(11) if any(p[d]>freq[d] for p in profiles)]
    return min(remain),max(remain)


def profile_bounds(n,bounds,root_count=6):
    profiles=available_profiles(n,tuple(lo for lo,hi in bounds[:root_count]))
    ranges=[(a,b) for a in range(5,11) for b in range(a,11)]
    demand=[sum(a<=lo<=hi<=b for lo,hi in bounds) for a,b in ranges]
    tight=set()
    for p in profiles:
        slack=[sum(p[a:b+1])-m for (a,b),m in zip(ranges,demand)]
        if min(slack)>=0:
            tight.add(sum(1<<i for i,gap in enumerate(slack) if not gap))
    if not tight:
        raise host_tools()["lib"]["Impossible"]("degree intervals exceed profile capacity")
    reduced={}
    for lo,hi in set(bounds):
        possible=[]
        for d in range(lo,hi+1):
            extra=sum(1<<i for i,(a,b) in enumerate(ranges) if a<=d<=b and not(a<=lo and hi<=b))
            if any(not extra&mask for mask in tight):
                possible.append(d)
        if not possible:
            raise host_tools()["lib"]["Impossible"]("empty local degree range")
        reduced[lo,hi]=(min(possible),max(possible))
    return [reduced[row] for row in bounds]

def match_upper(graph,needed):
    """Upper-bound a graph matching by half its bipartite double-cover size."""
    if needed<=0:
        return needed
    used=0
    for x,row in enumerate(graph):
        options=row&~used
        if not used>>x&1 and options:
            used|=(1<<x)|(options&-options)
            if used.bit_count()>=2*needed:
                return needed
    right={}
    def augment(x,seen):
        for y in host_tools()["lib"]["bits"](graph[x]):
            if y in seen:
                continue
            seen.add(y)
            if y not in right or augment(right[y],seen):
                right[y]=x
                return True
        return False
    total=sum(augment(x,set()) for x,row in enumerate(graph) if row)
    return min(needed,total//2)


def link_bounds(state,bounds):
    n=state.n
    t=(n-1)//2
    outside=state.all&~63
    fixed=Counter((x,c) for tri,c in state.blocks.items() if min(tri)>=6 for x in tri)
    new=bounds[:]
    for x in range(6,n):
        s=(state.g[1][x]&63).bit_count()
        for c in (0,1):
            through=s if c and x>=21 else 1 if c else 6-s
            fixed_count=through+fixed[x,c]
            upper=new[x][1] if c else t-new[x][0]
            needed=max(0,upper-fixed_count)
            if not needed:
                continue
            graph=[0]*n
            for y in host_tools()["lib"]["bits"](outside&state.free[x]&~state.g[1-c][x]):
                graph[y]=state.candidates(x,y,c)&outside
            cap=fixed_count+match_upper(graph,needed)
            lo,hi=new[x]
            new[x]=(lo,min(hi,cap)) if c else (max(lo,t-cap),hi)
            if new[x][0]>new[x][1]:
                raise host_tools()["lib"]["Impossible"]("exterior block matching bound")
    return new


def extension(signatures,solver,budget,certificate,n=33,balanced=True,sieve_only=False,matching_cuts=False,matching_support=False,
              formula_consumer=None):
    host=host_tools()
    state=host["lib"]["State"](n)
    for y,(i,j) in enumerate(combinations(range(6),2),6):
        state.block((i,j,y),1)
        for v in range(6):
            state.paint(v,y,int(v in (i,j)))
    for x,mask in enumerate(signatures,21):
        for v in range(6):
            state.paint(v,x,(mask>>v)&1)
    if balanced:
        bounds=[(8,8)]*33
    else:
        ds=tuple(5+sum((m>>i)&1 for m in signatures)//2 for i in range(6))
        bounds=[(d,d) for d in ds]+[outside_bounds(n,ds)]*(n-6)
    try:
        state.propagate(bounds)
        if matching_support:
            support=runpy.run_path(str(Path(__file__).with_name("root-link-support.py")))["support"]
            support(state,bounds,host["lib"]["Impossible"])
        if matching_cuts:
            while True:
                new=link_bounds(state,bounds)
                if not balanced:
                    new=profile_bounds(n,new)
                if new==bounds:
                    break
                bounds=new
                state.propagate(bounds)
    except host["lib"]["Impossible"] as e:
        return str(e),0
    if sieve_only:
        return "open",0
    if formula_consumer is not None:
        formula,_,_=host["solve"](state,bounds,solver,budget,neighborhoods=True,clique_cuts=True,compile_only=True)
        return formula_consumer(formula)
    return host["solve"](state,bounds,solver,budget,certificate,neighborhoods=True,clique_cuts=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path)
    parser.add_argument("--input",type=Path)
    parser.add_argument("--extend",action="store_true")
    parser.add_argument("--sieve-only",action="store_true")
    parser.add_argument("--matching-cuts",action="store_true")
    parser.add_argument("--matching-support",action="store_true")
    parser.add_argument("--slice",nargs=2,type=int,metavar=("RESIDUE","MODULUS"))
    parser.add_argument("--cases",type=int,nargs="+")
    parser.add_argument("--unknown-from",type=Path,nargs="+")
    parser.add_argument("--budget",type=int,default=25000)
    parser.add_argument("--solver",default="cadical195")
    parser.add_argument("--proof-root",type=Path)
    parser.add_argument("--unrestricted",type=int,choices=(31,33))
    parser.add_argument("--maximum",type=int,choices=range(6,11))
    parser.add_argument("--stop-width",type=int,default=6,choices=range(1,7))
    args=parser.parse_args()
    if args.input:
        table=json.loads(args.input.read_text())
        states,sizes=table["signatures"],table["levelSizes"]
    elif args.unrestricted:
        families=degree_families(args.unrestricted)
        if args.maximum is not None:
            families=[ds for ds in families if ds[0]==args.maximum]
        states,sizes=different_degrees(args.unrestricted,families,args.stop_width)
    else:
        states,sizes=classify()
    table={"order":args.unrestricted or 33,"balanced":not args.unrestricted,"levelSizes":sizes,"signatures":states}
    if args.extend:
        results={}
        ids=range(len(states)) if args.cases is None else args.cases
        if args.unknown_from:
            unknown=set()
            for path in args.unknown_from:
                prior=json.loads(path.read_text())
                assert prior["signatures"]==states
                unknown.update(int(i) for i,r in prior["extension"].items() if r[0]=="UNKNOWN")
            ids=[i for i in ids if i in unknown]
        if args.slice:
            remainder,modulus=args.slice
            assert 0<=remainder<modulus
            ids=[i for i in ids if i%modulus==remainder]
        for i in ids:
            dest=args.proof_root/f"case-{i}" if args.proof_root else None
            results[i]=extension(states[i],args.solver,args.budget,dest,args.unrestricted or 33,not args.unrestricted,
                                 args.sieve_only,args.matching_cuts,args.matching_support)
            if len(ids)<100:
                print(i,*results[i],flush=True)
        table["extension"]=results
        print("extension results",dict(Counter(r[0] for r in results.values())),flush=True)
    if args.out:
        args.out.write_text(json.dumps(table,separators=(",",":"))+"\n")
