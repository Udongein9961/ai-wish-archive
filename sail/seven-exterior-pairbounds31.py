"""Pair-mate bounds in the fully colored subgraph consisting of a root, its side and one exterior point."""
from itertools import combinations


def bounds(adj,red):
    n=len(adj);p=n;v=n+1;N=n+2;U=(1<<N)-1
    graph=[a|(1<<p)|(((red>>x)&1)<<v) for x,a in enumerate(adj)]+[(1<<n)-1,red]
    graph=[[(U^(1<<x)^a) for x,a in enumerate(graph)],graph]
    fixed={}
    for x in range(0,n,2):
        t=(x,x+1,p)
        for j in range(3):fixed[tuple(sorted((t[j-2],t[j-1])))]=t[j]
    labels=[{},{}]
    for c in (0,1):
        g=graph[c]
        for x,y in combinations(range(N),2):
            if not g[x]>>y&1:continue
            both=g[x]&g[y];possible=0
            for z in range(N):
                if not both>>z&1 or both&g[z]:continue
                if any(fixed.get(tuple(sorted((i,j))),k)!=k for i,j,k in ((x,y,z),(x,z,y),(y,z,x))):continue
                possible |= 1<<z
            labels[c][x,y]=possible
    def minimum(x,c,own):
        q=c^1;g=graph[q]
        known=graph[c][x]&graph[c][v]
        domain=known|(1<<x)|(1<<v)
        other=g[x]&g[v]
        tasks=[(a,b) for a,b in combinations((i for i in range(N) if other>>i&1),2) if g[a]>>b&1]
        domains=[labels[q][e]&domain for e in tasks]
        masks=[(1<<a)|(1<<b) for a,b in tasks]
        external_allowed=[e not in fixed for e in tasks]
        conflict=[sum(1<<j for j,(a,b) in enumerate(tasks) if i!=j and
                    (masks[i]&masks[j] or (g[a]&masks[i])==masks[i] or (g[b]&masks[i])==masks[i]
                     or (g[y]&masks[j])==masks[j] or (g[z]&masks[j])==masks[j]))
                  for i,(y,z) in enumerate(tasks)]
        def valid(k):
            fresh=((1<<k)-1)<<N
            work=[a|(fresh if permit else 0) for a,permit in zip(domains,external_allowed)]
            def test(left,used):
                if not left:return True
                h=min((i for i in range(len(tasks)) if left>>i&1),
                      key=lambda i:(work[i].bit_count(),-(left&conflict[i]).bit_count()))
                opts=work[h];unused=opts&fresh&~used;opts=(opts^unused)|(unused&-unused)
                while opts:
                    f=opts&-opts;opts^=f
                    changed=[i for i in range(len(tasks)) if left&conflict[h]&(1<<i) and work[i]&f]
                    for i in changed:work[i]^=f
                    if test(left^(1<<h),used|f):return True
                    for i in changed:work[i]|=f
                return False
            return test((1<<len(tasks))-1,0)
        cap=7-known.bit_count() if own else 31-N
        for k in range(cap+1):
            if valid(k):return known.bit_count()+k
        return known.bit_count()+cap+1
    return [(minimum(x,(red>>x)&1,True),minimum(x,1^((red>>x)&1),False)) for x in range(n)]


def allowed_types(adj,allowed,red,d,local):
    result=[]
    for x,(own,opp) in enumerate(local):
        rc=(red>>x)&1;dv=d if rc else 15-d
        ok=0
        for j in range(6):
            if not allowed[x]>>j&1:continue
            dx=5+j if rc else 10-j
            w=max(own,opp-31+2*(dx+dv))
            if w<=min(7,dx,dv):ok |= 1<<j
        result.append(ok)
    return result
