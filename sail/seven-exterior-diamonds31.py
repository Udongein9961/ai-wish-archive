"""Filter point degrees using all fourteen-edge six-sets on a known side and one exterior row."""
from itertools import combinations


def catalog(adj):
    n=len(adj);p=n
    G=[a|(1<<p) for a in adj]+[(1<<n)-1]
    fixed=[];extend=[]
    for size in (5,6):
        for t in combinations(range(n+1),size):
            pairs=list(combinations(t,2))
            red=sum((G[x]>>y)&1 for x,y in pairs)
            for c,count in ((1,red),(0,len(pairs)-red)):
                absent=[e for e in pairs if (G[e[0]]>>e[1]&1)!=c] if count>=len(pairs)-1 else []
                if size==6 and count==14:
                    a,b=absent[0];fixed.append((c,a,b,tuple(x for x in t if x not in (a,b))))
                if size==5 and count>=9:extend.append((t,c,absent[0] if absent else None))
    return fixed,extend


def restrict(catalog,red,d,ds):
    fixed,extend=catalog;n=len(ds);p=n;v=n+1;ds=list(ds)+[1<<(n//2-5),1<<(d-5)]
    cores=list(fixed)
    for t,c,absent in extend:
        missed=[x for x in t if ((red>>x)&1)!=c]
        if absent and not missed:
            a,b=absent;cores.append((c,a,b,tuple(x for x in (*t,v) if x not in (a,b))))
        if not absent and len(missed)==1:
            a=missed[0];cores.append((c,a,v,tuple(x for x in t if x!=a)))
        if not absent and not missed:return [0]*n
    previous=None
    while ds!=previous:
        previous=ds[:]
        for c,a,b,common in cores:
            allowed=sum(1<<i for i in range(6) if (5+i if c else 10-i)<=8)
            eight_bit=1<<(3 if c else 2)
            for x in common:ds[x]&=allowed
            forced=[x for x in common if ds[x]==eight_bit]
            if len(forced)>1:return [0]*n
            if forced:
                for x in common:
                    if x!=forced[0]:ds[x]&=~eight_bit
            da=db=0
            for i in range(6):
                for j in range(6):
                    if not (ds[a]>>i&1 and ds[b]>>j&1):continue
                    k,l=sorted((5+i,5+j) if c else (10-i,10-j))
                    if (k,l) in ((6,8),(7,7),(7,8),(8,8)):da|=1<<i;db|=1<<j
            ds[a]=da;ds[b]=db
            if not all(ds):return [0]*n
    return ds[:n]
