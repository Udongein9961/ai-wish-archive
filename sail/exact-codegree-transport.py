"""Match integral codegree values at their block and their two endpoints."""
from collections import Counter,defaultdict
from itertools import combinations, product
from math import comb


def append(order,G,blocks,pair_w,roots,col,targets,entry,cut,maximum,gram,describe=None):
    t=(order-1)//2
    oriented=defaultdict(list);charges=defaultdict(lambda:defaultdict(list));pair_hist=defaultdict(list)
    def row():
        targets.append(0);return len(targets)-1
    def link(r,terms,sign):
        for v,n in terms:entry(r,v,n*sign)
    for root,a,R,B,star,own,inside in roots:
        charge=sum((r-b)*(2*i-t) for r,b,i in zip(R,B,G))
        for c,counts in enumerate((B,R)):
            k=a if c else t-a;Ls,Hs=star[c];moment=row();entry(moment,root,-own[c])
            obs=[(root,4*(t-k)*inside[c])]
            for j,count in enumerate(counts):
                if not count:continue
                i=G[j];kc=i if c else t-i;h=G.index(a);total=row();entry(total,root,-count)
                lo=Ls[j]//count;hi=Hs[j]//count
                # For one neighbor, the remaining ones cannot contribute outside their own intervals.
                lo=max(lo,own[c]-sum(Hs)+hi);hi=min(hi,own[c]-sum(Ls)+Ls[j]//count)
                for w in range(lo,hi+1):
                    if describe:describe(col,('spoke',root,c,j,w))
                    entry(total,col,1);entry(moment,col,w)
                    oriented[h,j,c,w].append((col,1));charges[h,j,c,w][charge].append((col,1))
                    obs.append((col,-(2*kc-1-w)*(2*k-1-w)));col+=1
            cut(obs)
    edges=((0,1),(0,2),(1,2))
    for v,(c,ds) in enumerate(blocks):
        r=row();entry(r,v,-1);d=[i if c else t-i for i in ds]
        types=[(G.index(ds[x]),G.index(ds[y]),c) for x,y in edges]
        ranges=[range(1,1+min(d[x],d[y],maximum)) for x,y in edges];seen=set()
        for ws in product(*ranges):
            if not 2*sum(d)-order<=sum(ws)<=sum(d):continue
            key=tuple(sorted(zip(types,ws)))
            if key in seen:continue
            if any((h,j,c,w) not in oriented or (j,h,c,w) not in oriented for ((h,j,c),w) in key):continue
            seen.add(key);entry(r,col,1)
            if describe:describe(col,('block',v,key))
            for ((h,j,c),w),n in Counter(key).items():pair_hist[h,j,c,w].append((col,n))
            col+=1
    for h,j,c,w in sorted(set(oriented)|set(pair_hist)):
        num=row();link(num,oriented[h,j,c,w],1)
        link(num,pair_hist[min(h,j),max(h,j),c,w],-2 if h==j else -1)
    for (h,j,c),ws in pair_w.items():
        num=row()
        for W in ws:entry(num,W,-1)
        for w in range(1,maximum+1):link(num,pair_hist[h,j,c,w],w)
    if gram:
        for (h,j,c,w),data in list(charges.items()):
            x,y=2*G[h]-t,2*G[j]-t
            constant=order*t//3+2*t+1+(t-3)*(4*w+4-order)+4*x*y-(2*t-5)*(2*c-1)*(x+y)
            other=charges[j,h,c,w]
            # A high-charge endpoint must have a sufficiently low-charge partner.
            for z in data:
                cut([p for q,ps in data.items() if q>=z for p in ps]+[(v,-n) for q,ps in other.items() if q<=constant-z for v,n in ps])
    return col
