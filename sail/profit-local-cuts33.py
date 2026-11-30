"""Separate necessary signed-graph substructures in a balanced high-profit neighborhood."""
from itertools import combinations


def obstructions(full,deleted,degrees):
    H=[((r<<1)|1) for r in full];H=[(1<<17)-2,*H]
    for a,b in deleted:H[1+a]^=1<<(1+b);H[1+b]^=1<<(1+a)
    ALL=(1<<17)-1;G=[tuple(ALL&~(r|1<<i) for i,r in enumerate(H)),tuple(H)]
    degree=[8,*degrees]
    def edges(t):return list(combinations(t,2))
    def rays(t,q):return [(x,y) for x in t for y in q]
    def observed(adj,vs):
        common=ALL
        for v in vs:common&=adj[v]
        return [i for i in range(17) if common>>i&1]
    for c,adj in enumerate(G):
        for T in combinations(range(17),7):
            matches=[p for p in edges(T) if adj[p[0]]>>p[1]&1]
            if len(matches)>=19:yield [(x,y,c) for x,y in matches[:19]],[]
        for t in combinations(range(17),3):
            tri=edges(t)
            if not all(adj[x]>>y&1 for x,y in tri):continue
            q=observed(adj,t)
            if len(q)>5:yield [(x,y,c) for x,y in tri+rays(t,q[:6])],[]
            for v in q:
                near=[w for w in q if adj[v]>>w&1]
                if len(near)>=3:yield [(x,y,c) for x,y in edges((*t,v))+rays((*t,v),near[:3])],[]
            for four in combinations(q,4):
                if not any(adj[x]>>y&1 for x,y in edges(four)):
                    yield [(x,y,c) for x,y in tri+rays(t,four)]+[(x,y,1-c) for x,y in edges(four)],[]
            def cycles(path):
                u=path[-1]
                for w in q:
                    if not adj[u]>>w&1:continue
                    if len(path)>=3 and w==path[0] and path[1]<u:yield path
                    if w>path[0] and w not in path:yield from cycles(path+(w,))
            for start in q:
                for ring in cycles((start,)):
                    es=list(zip(ring,ring[1:]+ring[:1]))
                    yield [(x,y,c) for x,y in tri+rays(t,ring)+es],[]
        for K in combinations(range(17),5):
            cl=edges(K)
            if not all(adj[x]>>y&1 for x,y in cl):continue
            for w in range(17):
                if w in K:continue
                kept=[x for x in K if adj[w]>>x&1]
                if len(kept)==5:yield [(a,b,c) for a,b in cl+rays((w,),kept)],[]
                if len(kept)!=4:continue
                antecedent=[(a,b,c) for a,b in cl+rays((w,),kept)]
                own=lambda v:degree[v] if c else 16-degree[v]
                for x in kept:
                    if own(x)==10:yield antecedent,[(x,degree[x])]
                for x,y in combinations(kept,2):
                    if min(own(x),own(y))>=9:yield antecedent,[(x,degree[x]),(y,degree[y])]


def clauses(full,meta,assignment):
    deleted={p for p,v in meta['delete'].items() if v in assignment}
    degree=[next(d for d,v in enumerate(flags,6) if v in assignment) for flags in meta['degrees']]
    added=set()
    for facts,classes in obstructions(full,deleted,degree):
        guards=set()
        for x,y,c in facts:
            if not x or not y:assert c==1;continue
            e=tuple(sorted((x-1,y-1)))
            if e not in meta['delete']:
                assert c==bool(full[e[0]]>>e[1]&1)
                continue
            v=meta['delete'][e];guards.add(v if c else -v)
        for x,d in classes:
            assert x!=0
            guards.add(-meta['degrees'][x-1][d-6])
        assert all(v not in assignment for v in guards)
        added.add(tuple(sorted(guards)))
    return sorted(added)
