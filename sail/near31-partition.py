"""Encode the two vertex classes in a maximum-thirteen coloring at order 31."""


def impose(h,state,bounds,pool,pairs,triples,formula,add,atmost):
    # Color 1 is blue in the degree-class count. Its eight-block points form L.
    assert h in (17,20) and state.n==31 and bounds[0]==(8,8)
    members=[pool.id() for _ in range(31)]
    def exactly(values,k):
        atmost(values,k);atmost([-v for v in values],len(values)-k)
    def conditional(flag,values,cap):
        first=len(formula);atmost(values,cap)
        for i in range(first,len(formula)):formula[i].append(-flag)
    exactly(members,31-h);add([members[0]])
    side=state.g[1][0];assert side.bit_count()==16
    exactly([m for j,m in enumerate(members) if side>>j&1],8 if h==17 else 7)
    for x,lx in enumerate(members):
        available=[v for v,(t,c) in triples.items() if c and x in t]
        given=sum(c for t,c in state.blocks.items() if x in t)
        exactly([*available,-lx],8-given)
        to_low=[];to_high=[]
        for y,ly in enumerate(members):
            if x==y or state.g[1][x]>>y&1:continue
            if state.g[0][x]>>y&1:
                to_low.append(ly);to_high.append(-ly);continue
            e=pairs[x][y]
            for group,lit in ((to_low,ly),(to_high,-ly)):
                v=pool.id();add([-v,lit]);add([-v,-e]);add([v,-lit,e]);group.append(v)
        if h==20:
            conditional(-lx,to_low,6);conditional(-lx,[-v for v in to_low],len(to_low)-6)
            conditional(lx,to_high,11);conditional(lx,[-v for v in to_high],len(to_high)-10)
        else:
            conditional(-lx,[-v for v in to_low],len(to_low)-7);conditional(lx,to_high,9)
