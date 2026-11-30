"""Change the four common roots inside a red five-clique of an induced diamond."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
PERMS=list(permutations(range(4)))
TRANS=[[sum((m>>i&1)<<p[i] for i in range(4)) for m in range(16)] for p in PERMS]
BASE=[(1<<i)|(1<<j) for i,j in combinations(range(4),2)]
BASE += [1<<i for i in range(4) for _ in range(2)]


def signatures(n):
    sigs=json.loads((HERE/f"universal-{n}-4.json").read_text())["signatures"]
    lookup={}
    for i,s in enumerate(sigs):
        key=tuple(sorted(s))
        for j,t in enumerate(TRANS):
            raw=tuple(sorted(t[m] for m in s))
            assert raw not in lookup or lookup[raw][0]==i
            if raw not in lookup:lookup[raw]=(i,[])
            # Carry a permutation from the labeled input to the catalog.
            inv=[0]*4
            for h,k in enumerate(PERMS[j]):inv[k]=h
            lookup[raw][1].append(TRANS[PERMS.index(tuple(inv))])
        assert key in lookup
    return sigs,lookup


def five_rows(sig,d,q):
    # Vertex y, then the six C-pair mates, the eight marked spoke mates,
    # and all free vertices. The five vertices of C+x are outside this list.
    rows=[15]+BASE[:6]+[16|(1<<i) for i in range(4)]
    rows.extend((1<<i)|(16 if q>>i&1 else 0) for i in range(4))
    rows.extend(m|((d>>j&1)<<4) for j,m in enumerate(sig))
    return tuple(sorted(rows))


@lru_cache(maxsize=500000)
def ports(rows):
    result=[]
    for omit in range(5):
        full=31^(1<<omit);tips=rows.count(full)
        if tips==0:continue
        if tips!=1 or 31 in rows:return ()
        low=(1<<omit)-1
        def drop(m):
            return (m&low)|((m>>(omit+1))<<omit)
        counts=Counter(drop(m) for m in rows)
        counts.subtract(BASE+[15])
        if min(counts.values())<0:return ()
        # The omitted point sees each outside row carrying its bit in red.
        red=tuple(sorted(drop(m) for m in rows if m>>omit&1))
        degree=(4+len(red))//2
        if (4+len(red))%2:return ()
        result.append((omit,tuple(sorted(counts.elements())),red,degree))
    return tuple(result)


def arm_keys(rows,lookup):
    result=[]
    for j,sig,red,degree in ports(rows):
        if sig not in lookup:return ()
        index,aliases=lookup[sig]
        canonical=min(tuple(sorted(t[m] for m in red)) for t in aliases)
        result.append((j,(index,canonical),degree))
    return result


def degree_cuts31(state,edges,bounds,assignments,fixed_roots,formula,strict=False):
    """Any new diamond through a known five-clique obeys the same degree theorems."""
    assert state.n==31
    allowed={(6,8),(7,7),(7,8),(8,8)}
    if not strict:allowed.update(((7,9),(8,9)))
    def classes(v,c):
        if v<fixed_roots:
            d,h=bounds[v];assert d==h
            return [(d if c else 15-d,None)]
        return [(d if c else 15-d,lit) for (x,d),lit in assignments.items() if x==v]
    def cliques(points,left,chosen,g):
        if left==0:
            yield chosen;return
        while points.bit_count()>=left:
            bit=points&-points;v=bit.bit_length()-1;points^=bit
            yield from cliques(points&g[v],left-1,chosen+(v,),g)
    for c in (0,1):
        g=state.g[c];opp=state.g[1-c];sgn=1 if c else -1
        ds={v:classes(v,c) for v in range(31)}
        for five in cliques((1<<31)-1,5,(),g):
            for v in range(31):
                if v in five:continue
                for tip in five:
                    four=[u for u in five if u!=tip]
                    if any(opp[v]>>u&1 for u in four):continue
                    guard=[-sgn*edges[v][u] for u in four if not g[v]>>u&1]
                    formula.append(guard+[-sgn*edges[v][tip]])
                    def exclude(lits):
                        formula.append(guard+[-k for k in lits if k is not None])
                    for u in four:
                        for d,k in ds[u]:
                            if d>=9:exclude([k])
                    eights={u:dict(ds[u])[8] for u in four if 8 in dict(ds[u])}
                    for group in combinations(eights,2 if strict else 3):exclude([eights[u] for u in group])
                    for d,k in ds[tip]:
                        for e,j in ds[v]:
                            if tuple(sorted((d,e))) not in allowed:exclude([k,j])


def high_neighborhoods(state,edges,bounds,formula):
    """Bound five-neighbor density at high roots using the separate order-31 and order-33 diamond theorems."""
    assert state.n in (31,33)
    n=state.n;through=(n-1)//2
    checked=0
    for i,(lo,hi) in enumerate(bounds):
        for c,d in ((1,lo),(0,through-hi)):
            if d<(9 if n==31 else 10):continue
            sign=1 if c else -1
            same=[v for v in range(n) if state.g[c][i]>>v&1]
            opp=[v for v in range(n) if state.g[1-c][i]>>v&1]
            def require(vs,need):
                nonlocal checked
                ls=[]
                for v,w in combinations(vs,2):
                    if state.g[1-c][v]>>w&1:
                        need-=1
                        if need==0:return
                    elif not state.g[c][v]>>w&1:ls.append(-sign*edges[v][w])
                checked+=1
                if len(ls)<need:formula.append([])
                elif need==1:formula.append(ls)
                else:formula.extend(ls[:j]+ls[j+1:] for j in range(len(ls)))
            for vs in combinations(same,5):require(vs,2)
            if n==31:
                for vs in combinations(same,4):
                    for w in opp:require((*vs,w),1)
    return checked


high_neighborhoods31=high_neighborhoods


def tighten31(state,bounds,impossible):
    """Every fixed diamond has feasible tips and at most one degree-eight root."""
    assert state.n==31
    domains=[set(range(lo,hi+1)) for lo,hi in bounds]
    allowed={(6,8),(7,7),(7,8),(8,7),(8,6),(8,8)}
    def roots(chosen,cand,common,graph):
        if len(chosen)==4:
            if common.bit_count()>=2:yield chosen,common
            return
        while cand:
            bit=cand&-cand;v=bit.bit_length()-1;cand^=bit
            yield from roots((*chosen,v),cand&graph[v],common&graph[v],graph)
    diamonds=[]
    for c in (0,1):
        for core,bits in roots((),state.all,state.all,state.g[c]):
            if bits.bit_count()>2:raise impossible("four-clique common neighbors")
            x,y=[i for i in range(31) if bits>>i&1]
            state.paint(x,y,1-c)
            diamonds.append((c,core,x,y))
    changed=True
    while changed:
        changed=False
        for c,core,x,y in diamonds:
            def own(v):return {d if c else 15-d for d in domains[v]}
            def narrow(v,ok):
                nonlocal changed
                keep={d if c else 15-d for d in ok}
                if not domains[v]<=keep:
                    domains[v]&=keep;changed=True
                    if not domains[v]:raise impossible("diamond degree domain")
            for v in core:narrow(v,range(5,9))
            forced=[v for v in core if min(own(v))==8]
            if len(forced)>1:raise impossible("two degree-eight universal roots")
            if forced:
                for v in core:
                    if v!=forced[0]:narrow(v,range(5,8))
            pairs=[(a,b) for a,b in allowed if a in own(x) and b in own(y)]
            narrow(x,[a for a,b in pairs]);narrow(y,[b for a,b in pairs])
    return [(min(ds),max(ds)) for ds in domains]
