"""Minimum total uses of two marked ring transverse fields for a two-leaf flux signal."""
from collections import deque
from functools import lru_cache


@lru_cache(None)
def single_power(arcs,which):
    lengths=[len(a[0]) for a in arcs]
    n=sum(lengths)
    if n%2:
        return None
    L=lengths[0]
    roots=(arcs[0][2],n-arcs[1][2])
    marks=(0,L)
    support={0,L}
    for a,path in zip(arcs,[range(1,L),range(n-1,L,-1)]):
        support.update(i for i,g in zip(path,a[1]) if g)
    cuts=sorted(set((*roots,*marks))|{i for i in range(n) if i not in support})
    sizes=tuple(2*((cuts[(k+1)%len(cuts)]-j)%n) for k,j in enumerate(cuts))
    ends={j:((k-1)%len(cuts),k) for k,j in enumerate(cuts)}
    start=((0,)*len(cuts),0,0,0)
    goal=(sizes,0,0,0)
    costs={start:0}
    work=deque([(0,start)])
    while work:
        cost,state=work.popleft()
        if costs[state]!=cost:
            continue
        if state==goal:
            return cost
        occ,y,x,v=state
        moves=[]
        for j in (*marks,*roots):
            if j not in support:
                continue
            bit=0 if j in marks else 1<<roots.index(j)
            i,k=ends[j]
            for a in (0,1):
                b=a if v&bit else 1-a
                if a<=occ[i]<=sizes[i]-1+a and b<=occ[k]<=sizes[k]-1+b:
                    after=list(occ)
                    after[i]+=1-2*a
                    after[k]+=1-2*b
                    moves.append(((tuple(after),y^bit,x,v),int(j in marks)))
        for s,arc in enumerate(arcs):
            bit=1<<s
            if arc[4] and v&bit:
                moves.append(((occ,y,x^bit,v),0))
            if arc[3] and ((s==which)^bool((y^x)&bit)):
                moves.append(((occ,y,x,v^bit),0))
        for dest,price in moves:
            new=cost+price
            if new<costs.get(dest,new+1):
                costs[dest]=new
                if price:
                    work.append((new,dest))
                else:
                    work.appendleft((new,dest))
    return None
