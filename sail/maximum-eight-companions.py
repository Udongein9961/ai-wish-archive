"""Impose the common-neighbor graph of every saturated spoke at a named eight-root."""
from itertools import combinations


def statistics(g):
    tri=[t for t in combinations(range(len(g)),3) if all(g[x]>>y&1 for x,y in combinations(t,2))]
    return (sum(r.bit_count() for r in g)//2,len(tri),
            [r.bit_count() for r in g],[sum(v in t for t in tri) for v in range(len(g))])


def cuts(graphs,state,bounds,roots,classes,edges,triples,pool,formula,thresholds,force_count):
    assert state.n==31 and graphs
    stats=[statistics(g) for g in graphs]
    intervals=[(min(vals),max(vals)) for vals in ([s[i] for s in stats] for i in (0,1))]
    intervals.extend((min(vals),max(vals)) for vals in ([v for s in stats for v in s[i]] for i in (2,3)))
    def conjunction(lits):
        if any(x is False for x in lits):return False
        vals=sorted({x for x in lits if x is not True})
        if not vals:return True
        if len(vals)==1:return vals[0]
        flag=pool.id()
        formula.extend([[-flag,v] for v in vals])
        formula.append([flag,*[-v for v in vals]])
        return flag
    def apply_range(lits,interval,guards):
        if any(x is False for x in guards):return
        prefix=[-x for x in guards if x is not True]
        fixed=sum(x is True for x in lits)
        vals=[x for x in lits if x is not False and x is not True]
        lo,hi=(k-fixed for k in interval)
        if hi<0 or lo>len(vals):
            formula.append(prefix);return
        if hi<len(vals):formula.append(prefix+[-thresholds(vals)[hi]])
        if lo>0:formula.append(prefix+[-thresholds([-v for v in vals])[len(vals)-lo]])
    for p in range(roots):
        if bounds[p]!=(8,8):continue
        pairs=[set(t)-{p} for t,c in state.blocks.items() if c==1 and p in t]
        assert len(pairs)==8
        side=sorted(set.union(*pairs))
        def red(x,y):
            if state.g[1][x]>>y&1:return True
            if state.g[0][x]>>y&1:return False
            return edges[x][y]
        cliques={}
        for size in (3,4):
            for t in combinations(side,size):
                cliques[t]=conjunction([red(x,y) for x,y in combinations(t,2)])
        for y in side:
            own=next(q-{y} for q in pairs if y in q)
            others=[v for v in side if v!=y and v not in own]
            links=[red(y,v) for v in others]
            count=7-sum(l is True for l in links)
            vals=[l for l in links if l is not False and l is not True]
            if count>len(vals):continue
            saturated=True if count<=0 else thresholds(vals)[count-1]
            for k in (0,1):
                selected={t:l for t,l in cliques.items() if len(t)==k+3 and y in t and not own.intersection(t)}
                apply_range(list(selected.values()),intervals[k],[saturated])
                for v in others:
                    apply_range([l for t,l in selected.items() if v in t],intervals[2+k],[saturated,red(y,v)])
