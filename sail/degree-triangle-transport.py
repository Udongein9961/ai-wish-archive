"""Pair the three rooted views of every degree-labelled pair-colored triangle."""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,product
from math import comb


def missing_clique_edges(n,parts):
    q,r=divmod(n,parts)
    return parts*comb(q,2)+r*q


@lru_cache(maxsize=None)
def signed_interval(k,size,deficit):
    bounds=[]
    for doubles in range(max(0,size-k),size//2+1):
        singles=size-2*doubles
        fixed=doubles+2*comb(doubles,2)+doubles*singles
        bounds.append((max(doubles,fixed-deficit),fixed+comb(singles,2)))
    return max(missing_clique_edges(size,5),min(v[0] for v in bounds)),min(
        comb(size,2)-missing_clique_edges(size,4),max(v[1] for v in bounds))


def append(N,G,blocks,pair_w,roots,col,targets,entry,cut,describe=None):
    wedge={};mono=defaultdict(list);incidence=defaultdict(list)
    core=[frozenset(s) for n in range(1,len(G)) for s in combinations(G,n)]
    def equation(table,key):
        if key not in table:
            table[key]=len(targets);targets.append(0)
        return table[key]
    for j,(c,t) in enumerate(blocks):
        for colors in product((0,1),repeat=3):
            if c:continue  # both marked colors share the same unordered degree triples
            edges=dict(zip(combinations(range(3),2),colors));views=[]
            for i in range(3):
                sides=sorted((t[h],edges[tuple(sorted((h,i)))]) for h in range(3) if h!=i)
                views.append((t[i],*sides))
            # Labeled edge patterns may duplicate columns when some degrees agree.
            for view in views:entry(equation(wedge,view),col,1)
            if describe:describe(col,('triangle',t,colors))
            if len(set(colors))==1:
                color=colors[0];mono[color,t].append(col)
                for h,k in combinations(range(3),2):
                    incidence[G.index(t[h]),G.index(t[k]),color].append(col)
            col+=1
    for j,(c,t) in enumerate(blocks):cut([(j,1)]+[(v,-1) for v in mono[c,t]])
    for key,vs in incidence.items():
        row=len(targets);targets.append(0)
        for v,count in Counter(vs).items():entry(row,v,count)
        for v in pair_w[key]:entry(row,v,-1)
    induced=defaultdict(lambda:([],[]))
    for v,a,R,B,star,own,inside in roots:
        group={(i,c):count for counts,c in ((R,1),(B,0)) for i,count in zip(G,counts) if count}
        for x,y in combinations_with_replacement(sorted(group),2):
            count=comb(group[x],2) if x==y else group[x]*group[y]
            if count:entry(equation(wedge,(a,x,y)),v,-count)
        for c,counts in enumerate((B,R)):
            k=sum(counts)//2;e=own[c]//2;d=k*k-e;lo,hi=star[c]
            for subset in core:
                idx=[j for j,x in enumerate(G) if x in subset];u=sum(counts[j] for j in idx)
                l,h=signed_interval(k,u,d);lother,hother=signed_interval(k,2*k-u,d)
                ls=sum(lo[j] for j in idx);hs=sum(hi[j] for j in idx)
                dlo=max(ls,2*e-sum(hi)+hs);dhi=min(hs,2*e-sum(lo)+ls)
                # e(S)-e(complement)=sum_{x in S} w(px)-e(A).
                low=max(l,lother+dlo-e);high=min(h,hother+dhi-e)
                bounds=induced[a,c,subset]
                if low:bounds[0].append((v,low))
                if high:bounds[1].append((v,-high))
    for (a,c,subset),(low,high) in induced.items():
        terms=[]
        for (cl,t),vs in mono.items():
            if c!=cl:continue
            count=sum(i==a and all(x in subset for j,x in enumerate(t) if j!=k) for k,i in enumerate(t))
            if count:terms.extend((v,count) for v in vs)
        cut(low+[(v,-n) for v,n in terms]);cut(high+terms)
    return col
