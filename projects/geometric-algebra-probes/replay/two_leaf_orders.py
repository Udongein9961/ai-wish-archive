"""Pareto-minimal nonzero bridge powers for flux-sensitive X probes on a ring with two leaves."""
from collections import deque


def _frontier(start,target,neighbors):
    """Multiobjective label setting with componentwise dominance on nonnegative edge costs."""
    start_cost = (0,0)
    labels = {start:{start_cost}}
    work = deque([(start,start_cost)])
    while work:
        state,cost = work.popleft()
        if cost not in labels[state] or state==target:
            continue
        if any(a<=cost[0] and b<=cost[1] for a,b in labels.get(target,())):
            continue
        for dest,kind in neighbors(state):
            pair = (cost[0]+(kind==1),cost[1]+(kind==2))
            points = labels.setdefault(dest,set())
            if any(a<=pair[0] and b<=pair[1] for a,b in points):
                continue
            points.difference_update([(a,b) for a,b in points if pair[0]<=a and pair[1]<=b])
            points.add(pair)
            if kind:
                work.append((dest,pair))
            else:
                work.appendleft((dest,pair))
    return sorted(labels.get(target,()))


def frontier(n,roots,active,probe,leaf_fields=3):
    """Sites 0..n-1 in cyclic order. Distinct roots, leaves n,n+1 in root order."""
    if (n<3 or len(roots)!=2 or len(set(roots))!=2 or any(not 0<=j<n for j in roots)
            or not 0<=active<1<<n or not 0<=probe<1<<(n+2) or not 0<=leaf_fields<4):
        raise ValueError('invalid ring, root pair or mask')
    if n%2:
        return []
    cuts=[j for j in range(n) if j in roots or not (active>>j)&1]
    lengths=[]
    occupied=[]
    for i,j in enumerate(cuts):
        length=2*((cuts[(i+1)%len(cuts)]-j)%n)
        lengths.append(length)
        occupied.append(sum((probe>>(((2*j+1+k)%(2*n))//2))&1 for k in range(length)))
    ends=[((cuts.index(r)-1)%len(cuts),cuts.index(r)) for r in roots]
    touched=sorted({i for pair in ends for i in pair})
    if any(2*occupied[i]!=lengths[i] for i in range(len(cuts)) if i not in touched):
        return []
    ends=[(touched.index(i),touched.index(j)) for i,j in ends]
    counts=tuple(occupied[i] for i in touched)
    sizes=tuple(lengths[i] for i in touched)
    parities=[((probe>>r)^(probe>>(n+s)))&1 for s,r in enumerate(roots)]
    start=(counts,0,0,0)
    target=(tuple(size-i for size,i in zip(sizes,counts)),0,0,0)

    def neighbors(state):
        occ,y,x,v=state
        for s,(i,j) in enumerate(ends):
            bit=1<<s
            if active & (1<<roots[s]):
                for a in (0,1):
                    b=a if v&bit else 1-a
                    if not (a<=occ[i]<=sizes[i]-1+a and b<=occ[j]<=sizes[j]-1+b):
                        continue
                    new=list(occ)
                    new[i]+=1-2*a
                    new[j]+=1-2*b
                    yield (tuple(new),y^bit,x,v),0
            if v&leaf_fields&bit:
                yield (occ,y,x^bit,v),0
            if parities[s]^(((y^x)>>s)&1):
                yield (occ,y,x,v^bit),s+1
    return _frontier(start,target,neighbors)


def separated_leaf_frontier(lengths,offsets):
    """Two unflipped frozen sites, one active root in each arc, probe X_leaf1 X_leaf2."""
    if len(lengths)!=2 or len(offsets)!=2 or any(not 0<d<L for L,d in zip(lengths,offsets)):
        raise ValueError('need two arcs and an interior root in each')
    if any(L%2 for L in lengths):
        return []
    return [tuple(2*((L+2*min(d,L-d)-1)//(2*min(d,L-d))) for L,d in zip(lengths,offsets))]
