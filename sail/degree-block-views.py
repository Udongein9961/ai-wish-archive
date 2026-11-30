"""Project each marked block onto the neighbor counts of a distinguished degree set."""
from collections import defaultdict
from itertools import combinations,combinations_with_replacement
from math import comb


def append(N,G,blocks,pair_w,roots,col,targets,entry,cut,cap,describe=None,marks=None):
    n=sum(N.values());t=(n-1)//2
    subsets=[frozenset(s) for m in range(1,len(G)) for s in combinations(G,m)]
    marks=marks if marks is not None else [s for s in subsets if (sum(N[i] for i in s),tuple(sorted(s)))<
           (sum(N[i] for i in G if i not in s),tuple(sorted(i for i in G if i not in s)))]
    def equation(table,key):
        if key not in table:table[key]=len(targets);targets.append(0)
        return table[key]
    coarse={v:j for j,v in enumerate(blocks)};edges=((0,1),(0,2),(1,2));oldw={}
    for (h,j,c),vs in pair_w.items():
        ids=[i for i,(g,ds) in enumerate(blocks) if g==c and (G[h] in ds and G[j] in ds) and (h!=j or ds.count(G[h])>1)]
        assert len(vs)==len(ids)
        oldw.update({(i,h,j):v for i,v in zip(ids,vs)})
    for mark in marks:
        s=sum(N[i] for i in mark);fine=set();marg={};types={};wtype={};wlimits=defaultdict(lambda:[[],[]]);partners=defaultdict(lambda:[[],[],[]])
        for v,a,R,B,star,own,inside in roots:
            u=sum(q for j,q in zip(G,R) if j in mark);X=(a,u);fine.add(X)
            for c,counts in enumerate((B,R)):
                k=a if c else t-a;lo,hi=star[c]
                for j,g in enumerate(G):
                    if counts[j]:
                        entry(equation(marg,(X,c,g)),v,-counts[j]);pair=wlimits[X,c,g]
                        pair[0].append((v,max(lo[j],own[c]-sum(hi)+hi[j])))
                        pair[1].append((v,-min(hi[j],own[c]-sum(lo)+lo[j])))
                for S in subsets:
                    q=sum(g for i,g in zip(G,counts) if i in S);bounds=partners[X,c,S]
                    if q>k:bounds[0].append((v,q-k))
                    if q>1:bounds[1].append((v,-(q//2)))
        for xs in combinations_with_replacement(sorted(fine),3):
            ds=tuple(x[0] for x in xs);selected=[int(d in mark) for d in ds]
            num=sum(selected)
            for c in (0,1):
                key=(c,tuple(sorted(ds,key=G.index)))
                if key not in coarse:continue
                block=coarse[key];deg=[i if c else t-i for i in ds]
                views=[q if c else s-b-q for (_,q),b in zip(xs,selected)]
                limits=[[0,0] for _ in edges];possible=True
                for size,bits,neighbors in ((s,selected,views),(n-s,[1-b for b in selected],[2*k-q for k,q in zip(deg,views)])):
                    q=size-sum(bits);counts=[v-sum(bits)+b for b,v in zip(bits,neighbors)]
                    if any(v<0 or v>q for v in counts) or sum(counts)>2*q:
                        possible=False;break
                    for pos,(i,j) in enumerate(edges):
                        k=3-i-j
                        limits[pos][0]+=bits[k]+max(0,counts[i]+counts[j]-q)
                        limits[pos][1]+=bits[k]+min(counts[i],counts[j],q-counts[k])
                if not possible:continue
                for (i,j),r in zip(edges,limits):r[1]=min(r[1],cap,deg[i],deg[j])
                if any(l>h for l,h in limits) or sum(h for l,h in limits)<2*sum(deg)-n:continue
                v=col;col+=1
                if describe:describe(v,('block',mark,c,xs))
                entry(equation(types,block),v,1);cw=[]
                for h,X in enumerate(xs):
                    other=[ds[i] for i in range(3) if i!=h]
                    for g in other:entry(equation(marg,(X,c,g)),v,1)
                    for S in subsets:
                        if all(i in S for i in other):partners[X,c,S][2].append((v,1))
                for (i,j),(lo,hi) in zip(edges,limits):
                    w=col;col+=1;cw.append(w)
                    if describe:describe(w,('edge',mark,c,xs,i,j))
                    cut([(v,lo),(w,-1)]);cut([(v,-hi),(w,1)])
                    h,k=sorted((G.index(ds[i]),G.index(ds[j])))
                    entry(equation(wtype,(block,h,k)),w,1)
                    for x,y in ((i,j),(j,i)):
                        pair=wlimits[xs[x],c,ds[y]];pair[0].append((w,-1));pair[1].append((w,1))
                cut([(v,2*sum(deg)-n)]+[(w,-1) for w in cw]);cut([(v,-sum(deg))]+[(w,1) for w in cw])
        for j in range(len(blocks)):entry(equation(types,j),j,-1)
        for key,w in oldw.items():entry(equation(wtype,key),w,-1)
        for low,high in wlimits.values():cut(low);cut(high)
        for low,high,obs in partners.values():
            cut(low+[(v,-1) for v,_ in obs]);cut(high+obs)
    # The sum of the codegree columns on each marked projection is at most t per (unordered) pair.
    return col,len(marks)*(n*t//3+t*comb(n,2))
