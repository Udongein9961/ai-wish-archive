"""Complete host search after fixing the three residual red matchings."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import argparse
import gzip
import json
import runpy
import sys

lib=runpy.run_path(str(Path(__file__).with_name("core-extension-sieve.py")))
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/".sail-sat"))
from pysat.card import CardEnc, EncType, ITotalizer
from pysat.formula import IDPool
from pysat.solvers import Solver


def weighted_bits(weights,pool,clauses):
    """Return the exact binary sum of nonnegative weights on Boolean literals."""
    buckets=[]
    def put(k,v):
        while len(buckets)<=k:
            buckets.append([])
        buckets[k].append(v)
    for literal,weight in weights:
        for k in range(weight.bit_length()):
            if weight>>k&1:
                put(k,literal)
    k=0
    result=[]
    while k<len(buckets):
        row=buckets[k]
        while len(row)>=2:
            args=[row.pop() for _ in range(min(3,len(row)))]
            parity,carry=pool.id(),pool.id()
            for mask in range(1<<len(args)):
                clauses.append([v if not mask>>j&1 else -v for j,v in enumerate(args)]
                               +[parity if mask.bit_count()%2 else -parity])
            if len(args)==2:
                a,b=args
                clauses.extend(([-a,-b,carry],[a,-carry],[b,-carry]))
            else:
                for a,b in combinations(args,2):
                    clauses.extend(([-a,-b,carry],[a,b,-carry]))
            row.append(parity)
            put(k+1,carry)
        result.append(row[0] if row else None)
        k+=1
    return result


def solve(state,bounds,solver,budget,certificate=None,neighborhoods=False,profiles=None,clique_cuts=False,gram=False,
          maximal_links=None,compile_only=False,density_roots=0,unique_spine=False,symmetries=(),center_sides=None,
          balanced_roots=0,balanced_pairs=0,covered_points=(),tight_four=False,maximum_codegree=0,codegree_roots=0,
          first_internal_bounds=None,near31_high=None,partial_zero_roots=None,profile_roots=3,root_incidence=0,diamond_degree_cuts=False,high_neighborhoods=False,profile_callback=None,profile_choice_callback=None,coverage_roots=None,coverage_interior=None,seven_cap=False,opposite_internal=False,retain_center=False):
    n=state.n
    focus=None if coverage_roots is None else set(coverage_roots)
    interior=None if coverage_interior is None else set(coverage_interior)
    if interior is not None:
        assert n in (31,33) and interior and focus is None and partial_zero_roots is None
        assert not (balanced_roots or gram or root_incidence or center_sides or first_internal_bounds or neighborhoods or profile_callback)
    if focus is not None:
        assert n==31 and 0 in focus and partial_zero_roots is None and not (balanced_roots or gram or root_incidence or center_sides or first_internal_bounds or neighborhoods or profile_callback)
    native_red={v for v in range(n) if state.g[1][0]>>v&1}
    far_side=set(range(1,n))-native_red
    if opposite_internal:assert interior==native_red and (n,len(native_red)) in ((31,14),(33,16))
    if retain_center:assert interior is not None
    if partial_zero_roots is not None:
        partial_zero_roots=set(partial_zero_roots)
        assert not (center_sides or balanced_roots or near31_high or unique_spine or gram)
    pairs=list(combinations(range(n),2))
    pool=IDPool()
    lookup={p:pool.id() for p in pairs}
    pool_edges=[[0]*n for _ in range(n)]
    fixed={}
    for (x,y),v in lookup.items():
        pool_edges[x][y]=pool_edges[y][x]=v
        for c in (0,1):
            if state.g[c][x]>>y&1:
                fixed[v]=bool(c)
    formula=[]
    def add(row):
        reduced=[]
        for z in row:
            if abs(z) in fixed:
                if fixed[abs(z)]==(z>0):
                    return
            else:
                reduced.append(z)
        formula.append(reduced)
    def sail(t,c,guard):
        a,b,d=t
        sign=-1 if c else 1
        for x in range(n):
            if x not in t:
                add([*guard,sign*pool_edges[x][a],sign*pool_edges[x][b],sign*pool_edges[x][d]])
    options={p:[[],[]] for p in pairs if state.free[p[0]]>>p[1]&1}
    triples={}
    for t,c in state.blocks.items():
        sail(t,c,[])
    for (a,b),choices in options.items():
        for c in (0,1):
            if state.g[1-c][a]>>b&1:
                continue
            mask=state.candidates(a,b,c)&~((1<<(b+1))-1)
            for d in lib["bits"](mask):
                t=(a,b,d)
                if interior is not None and len(interior.intersection(t))<2:
                    if not ((opposite_internal and c==1 and far_side.issuperset(t)) or (retain_center and 0 in t)):continue
                if focus is not None and focus.isdisjoint(t) and not (c==0 and all(v in native_red for v in t)):continue
                if c==0 and partial_zero_roots is not None and partial_zero_roots.isdisjoint(t):continue
                var=pool.id()
                triples[var]=(t,c)
                for x,y in combinations(t,2):
                    options[x,y][c].append(var)
                    add([-var,(1 if c else -1)*pool_edges[x][y]])
                sail(t,c,[-var])
    for p,(blue,red) in options.items():
        e=lookup[p]
        if (focus is None or not focus.isdisjoint(p)) and (interior is None or interior.issuperset(p) or (retain_center and 0 in p)):
            if partial_zero_roots is None or not partial_zero_roots.isdisjoint(p):add([e,*blue])
            add([-e,*red])
        both=blue+red
        if len(both)>1:
            mode=EncType.pairwise if len(both)<=10 else EncType.seqcounter
            formula.extend(CardEnc.atmost(both,bound=1,vpool=pool,encoding=mode).clauses)
    def atmost(values,limit):
        row=[]
        for z in values:
            if abs(z) in fixed:
                limit-=int(fixed[abs(z)]==(z>0))
            else:
                row.append(z)
        if limit<0:
            formula.append([])
        elif limit<len(row):
            formula.extend(CardEnc.atmost(row,bound=limit,vpool=pool,encoding=EncType.seqcounter).clauses)
    for x,(lo,hi) in enumerate(bounds):
        unknown=[pool_edges[x][y] for y in range(n) if y!=x and pool_edges[x][y] not in fixed]
        for vals,limit in ((unknown,2*hi-state.g[1][x].bit_count()),
                           ([-z for z in unknown],n-1-2*lo-state.g[0][x].bit_count())):
            if limit<0:
                formula.append([])
            elif limit<len(vals):
                formula.extend(CardEnc.atmost(vals,bound=limit,vpool=pool,encoding=EncType.seqcounter).clauses)
    if near31_high is not None:
        runpy.run_path(str(Path(__file__).with_name("near31-partition.py")))["impose"](
            near31_high,state,bounds,pool,pool_edges,triples,formula,add,atmost)
    if covered_points:
        assert n==33 and all(lo==hi==8 for lo,hi in bounds)
        for root in covered_points:
            selected=[pool.id() for _ in range(n)];exception=[pool.id() for _ in range(n)]
            red=pool.id()
            atmost(selected,6);atmost([-v for v in selected],n-6);atmost(exception,2)
            for z in range(n):
                add([-exception[z],selected[z]])
                if z!=root:
                    e=pool_edges[root][z]
                    for c in (red,-red):
                        own=e if c==red else -e
                        add([-c,-selected[root],-selected[z],own])
                        add([-c,selected[root],-selected[z],-own])
            for x,y in pairs:
                e=pool_edges[x][y]
                for c in (red,-red):
                    own=e if c==red else -e
                    for z in (x,y):add([-c,-selected[x],-selected[y],own,exception[z]])
    if opposite_internal:
        internal=[v for v,(t,c) in triples.items() if (native_red if c==0 else far_side).issuperset(t)]
        known=sum((native_red if c==0 else far_side).issuperset(t) for t,c in state.blocks.items())
        atmost(internal,28-known);atmost([-v for v in internal],len(internal)-28+known)
    if maximum_codegree:
        # When the chosen edge maximizes own-color codegree in the host,
        # the same cap holds conditionally on either color of any other pair.
        for x,y in pairs:
            if codegree_roots and x>=codegree_roots:continue
            edge=pool_edges[x][y]
            for sign in (-1,1):
                if edge in fixed and fixed[edge]!=(sign>0):continue
                guard=[] if edge in fixed else [-sign*edge]
                right=[];cap=maximum_codegree
                for z in range(n):
                    if z in (x,y):continue
                    rays=[sign*pool_edges[v][z] for v in (x,y)]
                    if any(abs(v) in fixed and fixed[abs(v)]!=(v>0) for v in rays):continue
                    free=[v for v in rays if abs(v) not in fixed]
                    if not free:cap-=1
                    elif len(free)==1:right.append(free[0])
                    else:
                        common=pool.id();right.append(common)
                        add([common,-free[0],-free[1]])
                if cap<0:add(guard)
                elif cap<len(right):
                    encoded=CardEnc.atmost(right,bound=cap,vpool=pool,encoding=EncType.seqcounter).clauses
                    formula.extend(row+guard for row in encoded)
    if balanced_pairs:
        assert n==33 and all(lo==hi==8 for lo,hi in bounds)
        for x,y in pairs:
            edge=pool_edges[x][y]
            if x>=balanced_pairs or edge not in fixed:continue
            sign=1 if fixed[edge] else -1
            common=[];known=0
            for z in range(n):
                if z in (x,y):continue
                rays=[sign*pool_edges[u][z] for u in (x,y)]
                if any(abs(v) in fixed and fixed[abs(v)]!=(v>0) for v in rays):continue
                free=[v for v in rays if abs(v) not in fixed]
                if not free:known+=1
                elif len(free)==1:common.append(free[0])
                else:
                    flag=pool.id();common.append(flag)
                    for v in free:formula.append([-flag,v])
                    formula.append([flag,*[-v for v in free]])
            atmost(common,8-known)
            atmost([-v for v in common],len(common)+known-4)
    if neighborhoods:
        for x in range(n):
            for c,sign in ((0,-1),(1,1)):
                roots=[i for i in range(3) if state.g[c][x]>>i&1]
                regions=[]
                for i in roots:
                    region=state.g[c][i]&~(1<<x)
                    # At most one endpoint from each complete color-c block
                    # through i can be counted. The known color neighbors of
                    # i need not all have their partners in the known region.
                    marked=sum(color==c and i in t and x not in t for t,color in state.blocks.items())
                    degree_cap=bounds[i][1] if c else (n-1)//2-bounds[i][0]
                    safe=min(degree_cap,(n-1-state.g[1-c][i].bit_count())//2,
                             region.bit_count()-marked)
                    # Keep the original clause sequence whenever its bound
                    # already follows from the partial state.
                    cap=max(state.g[c][i].bit_count()//2,safe)
                    atmost([sign*pool_edges[x][y] for y in lib["bits"](region)],
                           cap)
                    regions.append(region)
                if len(roots)==3:
                    regions.append(sum(1<<v for v in range(3,n) if v!=x and
                                       sum(state.g[c][i]>>v&1 for i in roots)>=2))
                for region in regions:
                    # Any block of color c through x has at most one of its
                    # other two vertices inside this region.
                    atmost([(sign if region>>y&1 else -sign)*pool_edges[x][y]
                            for y in range(n) if y!=x],n-1-region.bit_count())
    if clique_cuts or maximal_links is not None:
        caps={3:5,4:3,5:1,6:0}
        if maximal_links==3:
            caps={3:4,4:1,5:0,6:-1}
        if maximal_links==4:
            caps[5]=0
            caps[6]=-1
            if tight_four:caps[4]=2
        for c,sign in ((0,-1),(1,1)):
            dense_sixes=set()
            def visit(vertices,available,common):
                if len(vertices) in caps:
                    bound=caps[len(vertices)]-common.bit_count()
                    if bound<0:
                        formula.append([])
                        return
                    flags=[]
                    for x in range(n):
                        if x in vertices or common>>x&1:
                            continue
                        if any(state.g[1-c][v]>>x&1 for v in vertices):
                            continue
                        unknown=[sign*pool_edges[v][x] for v in vertices if not state.g[c][v]>>x&1]
                        if not bound:
                            formula.append([-z for z in unknown])
                        elif len(unknown)==1:
                            flags.append(unknown[0])
                        else:
                            flag=pool.id()
                            formula.append([flag,*[-z for z in unknown]])
                            flags.append(flag)
                    if bound and len(flags)>bound:
                        atmost(flags,bound)
                if seven_cap and len(vertices)==4:
                    known=set(vertices)
                    extra={v:sum((state.g[c][v]>>u)&1 for u in vertices)
                           for v in range(n) if v not in known}
                    for u,v in combinations([w for w,k in extra.items() if k>=2],2):
                        if extra[u]+extra[v]+((state.g[c][u]>>v)&1)>=7:
                            dense_sixes.add(tuple(sorted((*vertices,u,v))))
                if len(vertices)<6:
                    for x in lib["bits"](available):
                        neighbor=common&state.g[c][x]
                        visit(vertices+(x,),neighbor&~((1<<(x+1))-1),neighbor)
            visit((),state.all,state.all)
            if seven_cap:
                assert n in (31,33)
                sevens={tuple(sorted((*t,x))) for t in dense_sixes for x in range(n) if x not in t}
                for vs in sorted(sevens):
                    atmost([sign*pool_edges[x][y] for x,y in combinations(vs,2)],18)
    if root_incidence:
        assert partial_zero_roots is None
        through=(n-1)//2
        def bound_count(lits,low,high):
            atmost(lits,high);atmost([-v for v in lits],len(lits)-low)
        incident=[[] for _ in range(n)]
        for lit,(tri,c) in triples.items():
            for x in tri:incident[x].append((lit,tri,c))
        for i in range(root_incidence):
            assert (state.g[0][i]|state.g[1][i]).bit_count()==n-1
            for c in (0,1):
                side=set(lib["bits"](state.g[c][i]));size=len(side)
                for x in sorted(side):
                    own=[];single=[];internal=[]
                    for lit,tri,color in incident[x]:
                        if i in tri:continue
                        num=sum(y in side for y in tri)
                        if num==1:
                            single.append(lit)
                            if c==color:own.append(lit)
                        elif num==3:internal.append(lit)
                    adjacent=[(1 if c else -1)*pool_edges[x][y] for y in sorted(side) if y!=x]
                    given=[(sum(y in side for y in tri),color) for tri,color in state.blocks.items() if x in tri and i not in tri]
                    known_own=sum(num==1 and color==c for num,color in given)
                    lo,hi=bounds[x] if c else (through-bounds[x][1],through-bounds[x][0])
                    # Every other block in color c can reach at most one
                    # different point of the side. Its count is the pair
                    # codegree plus the c-blocks missing the rest of this side.
                    bound_count(own+adjacent,lo-known_own,hi-known_own)
                    known_difference=sum((num==3)-(num==1) for num,color in given)
                    target=size-1-through-known_difference+len(single)
                    lits=internal+[-v for v in single]
                    bound_count(lits,target,target)
    if balanced_roots:
        assert n==33 and all(lo==hi==8 for lo,hi in bounds)
        def local_equal(values,total):
            atmost(values,total);atmost([-v for v in values],len(values)-total)
        for root in range(balanced_roots):
            for c,sign in ((0,-1),(1,1)):
                points=set(lib["bits"](state.g[c][root]));assert len(points)==16
                inner=[v for v,(t,k) in triples.items() if k!=c and all(x in points for x in t)]
                given=sum(k!=c and all(x in points for x in t) for t,k in state.blocks.items())
                pairs_in=[sign*pool_edges[x][y] for x,y in combinations(sorted(points),2)]
                local_equal([*inner,*pairs_in],72-given)
                atmost([-v for v in inner],len(inner)-8+given)
                # A c-block sharing just one point x with this side accounts
                # for one of the missing internal c-neighbors at x.
                for x in points:
                    single=[v for v,(t,k) in triples.items() if k==c and x in t and root not in t
                            and sum(y in points for y in t)==1]
                    known=sum(k==c and x in t and root not in t and sum(y in points for y in t)==1
                              for t,k in state.blocks.items())
                    adjacent=[sign*pool_edges[x][y] for y in points if y!=x]
                    local_equal(single+adjacent,8-known)
    if center_sides is not None:
        a,b,base,*pinned_arg=center_sides
        pinned=pinned_arg[0] if pinned_arg else (True,True)
        sides=[set(range(1,1+2*a)),set(range(1+2*a,n))]
        assert 1+2*(a+b)==n
        fixed_internal=0;all_internal=[]
        balanced=n==33 and all(lo==hi==8 for lo,hi in bounds)
        def exactly(values,number):
            atmost(values,number);atmost([-v for v in values],len(values)-number)
        for side,c,signing_known in zip(sides,(1,0),pinned):
            own=1 if c else -1
            inside=[v for v,(t,col) in triples.items() if col==1-c and all(x in side for x in t)]
            known=[t for t,col in state.blocks.items() if col==1-c and all(x in side for x in t)]
            fixed_internal+=len(known);all_internal.extend(inside)
            if c and first_internal_bounds is not None:
                lo,hi=first_internal_bounds
                atmost([-v for v in inside],len(inside)+len(known)-lo)
                atmost(inside,hi-len(known))
            if balanced:
                internal_edges=[own*pool_edges[x][y] for x,y in combinations(sorted(side),2)]
                exactly(inside+internal_edges,72-len(known))
                def outside_completed_matching(t):
                    return all(base[1-c][x]>>y&1 for x,y in combinations(t,2))
                if signing_known:
                    zero=[v for v in inside if outside_completed_matching(triples[v][0])]
                    needed=8-sum(outside_completed_matching(t) for t in known)
                    atmost([-v for v in zero],len(zero)-needed)
                if all(abs(v) in fixed for v in internal_edges):
                    count=sum(fixed[abs(v)]==(v>0) for v in internal_edges)
                    exactly(inside,72-count-len(known))
                for x in side:
                    single=[v for v,(t,col) in triples.items() if col==c and x in t and 0 not in t and
                            sum(y in side for y in t)==1]
                    used=sum(col==c and x in t and 0 not in t and sum(y in side for y in t)==1
                             for t,col in state.blocks.items())
                    local=[own*pool_edges[x][y] for y in side if y!=x]
                    exactly(single+local,8-used)
        total=(2*a*(a-1)+2*b*(b-1)-2*a*b)//3
        exactly(all_internal,total-fixed_internal)
    if unique_spine:
        for t in combinations(range(n),3):
            if t==(0,1,2):
                continue
            for c,sign in ((0,-1),(1,1)):
                inside=[pool_edges[i][j] for i,j in combinations(t,2)]
                if any(v in fixed and fixed[v]!=bool(c) for v in inside):
                    continue
                if not all(v in fixed for v in inside) and sum(x<3 for x in t)<2:
                    continue
                guard=[-sign*v for v in inside if v not in fixed]
                known=[]; maybe={}
                for x in range(n):
                    if x in t or any(state.g[1-c][v]>>x&1 for v in t):
                        continue
                    unknown=[sign*pool_edges[x][v] for v in t if not state.g[c][v]>>x&1]
                    if not unknown:
                        known.append(x)
                    elif len(unknown)==1:
                        maybe[x]=unknown[0]
                    else:
                        maybe[x]=pool.id()
                        add([maybe[x],*[-v for v in unknown]])
                if len(known)+len(maybe)<3:
                    continue
                trigger=[]
                if len(known)<3:
                    large=pool.id()
                    for row in CardEnc.atmost(list(maybe.values()),bound=2-len(known),vpool=pool,encoding=EncType.seqcounter).clauses:
                        add([large,*row])
                    trigger=[-large]
                for x,y in combinations([*known,*maybe],2):
                    add([*guard,*trigger,*[-maybe[z] for z in (x,y) if z in maybe],-sign*pool_edges[x][y]])
    for perm in symmetries:
        assert sorted(perm)==list(range(n))
        prefix=[]
        for x,y in pairs:
            a,b=pool_edges[x][y],pool_edges[perm[x]][perm[y]]
            if a==b or (a in fixed and b in fixed and fixed[a]==fixed[b]):
                continue
            add([*prefix,a,-b])
            flag=pool.id()
            add([*prefix,a,b,flag]);add([*prefix,-a,-b,flag])
            prefix=[-flag]
    if density_roots:
        assert maximal_links in (3,4)
        for i in range(density_roots):
            assert (state.g[0][i]|state.g[1][i]).bit_count()==n-1
            for c,sign in ((0,-1),(1,1)):
                same=list(lib["bits"](state.g[c][i]&~((1<<i)-1)))
                other=list(lib["bits"](state.g[1-c][i]&~((1<<i)-1)))
                def forbid_dense(points,missing):
                    need=5-maximal_links-missing
                    switches=[]
                    for a,b in combinations(points,2):
                        v=pool_edges[a][b]
                        if v in fixed:
                            if fixed[v]!=bool(c):
                                need-=1
                                if not need:
                                    return
                        else:
                            switches.append(-sign*v)
                    if len(switches)<need:
                        formula.append([])
                    elif need==1:
                        formula.append(switches)
                    else:
                        for j in range(len(switches)):
                            formula.append(switches[:j]+switches[j+1:])
                for group in combinations(same,5):
                    forbid_dense(group,0)
                if maximal_links==3:
                    for group in combinations(same,4):
                        for y in other:
                            forbid_dense((*group,y),1)
                if n==33 and all(lo==hi==8 for lo,hi in bounds):
                    side=state.g[c][i]
                    for x in lib["bits"](side):
                        neighbors=[sign*pool_edges[x][y] for y in lib["bits"](side&~(1<<x))]
                        atmost(neighbors,8)
                        atmost([-v for v in neighbors],len(neighbors)-4)
    if high_neighborhoods:
        runpy.run_path(str(Path(__file__).with_name("diamond-pivot.py")))["high_neighborhoods"](state,pool_edges,bounds,formula)
    if profiles is not None:
        required=Counter(lo for lo,hi in bounds[:profile_roots])
        assert all(lo==hi for lo,hi in bounds[:profile_roots])
        gram_roots=(3 if gram is True else int(gram)) if gram else 0
        assert 0<=gram_roots<=profile_roots
        possible=sorted({tuple(p[d]-required[d] for d in range(11)) for p in profiles
                         if all(p[d]>=k for d,k in required.items())})
        assert possible
        def thresholds(values):
            if not values:
                return []
            with ITotalizer(lits=values,ubound=len(values)-1,top_id=pool.top) as counter:
                pool.top=counter.top_id
                formula.extend(counter.cnf.clauses)
                return list(counter.rhs)
        def force_count(flag,number,positive,negative):
            if not 0<=number<=len(positive):
                formula.append([-flag])
                return
            if number<len(positive):
                formula.append([-flag,-positive[number]])
            if number:
                formula.append([-flag,-negative[len(positive)-number]])
        classes={d:[] for d in range(11) if any(p[d] for p in possible)}
        assignments={}
        for x in range(profile_roots,n):
            values=[pool_edges[x][y] for y in range(n) if x!=y and pool_edges[x][y] not in fixed]
            yes,no=thresholds(values),thresholds([-v for v in values])
            choices=[]
            known=state.g[1][x].bit_count()
            for d in classes:
                if 0<=2*d-known<=len(values):
                    v=pool.id()
                    classes[d].append(v)
                    choices.append(v)
                    assignments[x,d]=v
                    force_count(v,2*d-known,yes,no)
            formula.append(choices)
        groups={d:(thresholds(ids),thresholds([-v for v in ids])) for d,ids in classes.items()}
        select=[]
        for profile in possible:
            v=pool.id()
            select.append(v)
            for d,(pos,neg) in groups.items():
                force_count(v,profile[d],pos,neg)
        formula.append(select)
        if profile_choice_callback is not None:
            full=[tuple(p[d]+required[d] for d in range(11)) for p in possible]
            profile_choice_callback(state,bounds,profile_roots,zip(select,full),assignments,pool_edges,pool,formula,thresholds,triples)
        if profile_callback is not None:
            profile_callback(state,bounds,profile_roots,assignments,pool_edges,triples,pool,formula,thresholds,force_count)
        if diamond_degree_cuts:
            runpy.run_path(str(Path(__file__).with_name("diamond-pivot.py")))["degree_cuts31"](
                state,pool_edges,bounds,assignments,profile_roots,formula,strict=diamond_degree_cuts=="strict")
        if gram:
            through=(n-1)//2
            def signed(i,x):
                if x==i:
                    return 0
                assert (state.g[0][i]|state.g[1][i])>>x&1
                return 1 if state.g[1][i]>>x&1 else -1
            def deficit(i,t,c):
                return 0 if i in t else 2-sum(bool(state.g[c][i]>>x&1) for x in t)
            for i,j in combinations(range(gram_roots),2):
                delta_i,delta_j=(2*bounds[x][0]-through for x in (i,j))
                color=int(state.g[1][i]>>j&1)
                w=(state.g[color][i]&state.g[color][j]).bit_count()
                target=(n*(n-1)//6+2*through+1+(through-3)*(4*w+4-n)+4*delta_i*delta_j
                        -(2*through-5)*(2*color-1)*(delta_i+delta_j))
                weights=[]
                for x in range(n):
                    factor=signed(i,x)+signed(j,x)
                    if x<profile_roots:
                        target-=factor*(2*bounds[x][0]-through)
                        continue
                    terms=[(assignments[x,d],factor*(2*d-through)) for d in classes if (x,d) in assignments]
                    if not terms:
                        formula.append([])
                        continue
                    baseline=min(value for _,value in terms)
                    target-=baseline
                    for literal,value in terms:
                        assert (value-baseline)%4==0
                        if value>baseline:
                            weights.append((literal,(value-baseline)//4))
                for t,c in state.blocks.items():
                    target-=4*deficit(i,t,c)*deficit(j,t,c)
                for literal,(t,c) in triples.items():
                    weight=deficit(i,t,c)*deficit(j,t,c)
                    assert weight>=0
                    if weight:
                        weights.append((literal,weight))
                if target<0 or target%4:
                    formula.append([])
                    continue
                target//=4
                vector=weighted_bits(weights,pool,formula)
                if target>>len(vector):
                    formula.append([])
                for k,z in enumerate(vector):
                    if z is not None:
                        formula.append([z if target>>k&1 else -z])
                    elif target>>k&1:
                        formula.append([])
    if compile_only:
        return formula,pool_edges,triples
    with Solver(name=solver,bootstrap_with=formula,with_proof=bool(certificate)) as sat:
        sat.conf_budget(budget)
        result=sat.solve_limited()
        if result is True and (partial_zero_roots is not None or focus is not None or interior is not None):return "partial SAT",sat.accum_stats()["conflicts"]
        if result is True:
            witness=dict(state.blocks)
            witness.update({t:c for v in sat.get_model() if v in triples for t,c in [triples[v]]})
            edges={p:c for t,c in witness.items() for p in combinations(t,2)}
            assert len(witness)*3==len(edges)==n*(n-1)//2
            assert all(x in t or any(edges[tuple(sorted((x,y)))]!=c for y in t)
                       for t,c in witness.items() for x in range(n))
            print("VERIFIED SAT",sorted(witness.items()),flush=True)
        if certificate and result is False:
            certificate.mkdir(parents=True,exist_ok=False)
            with gzip.open(certificate/"formula.cnf.gz","wt",encoding="ascii",newline="\n") as f:
                f.write(f"p cnf {pool.top} {len(formula)}\n")
                for row in formula:
                    f.write(" ".join(map(str,[*row,0]))+"\n")
            proof=sat.get_proof() or []
            if "0" not in proof:
                # A bootstrap contradiction can precede trace initialization.
                # The independent RUP checker must still derive the empty clause.
                proof.append("0")
            with gzip.open(certificate/"proof.drat.gz","wt",encoding="ascii",newline="\n") as f:
                for row in proof:
                    f.write(row+"\n")
        return {None:"UNKNOWN",False:"UNSAT",True:"SAT"}[result],sat.accum_stats()["conflicts"]


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("n",type=int,choices=(27,31,33))
    cli.add_argument("links",type=int,choices=(3,4,5),nargs="?",default=3)
    cli.add_argument("--cases",nargs="+",type=int)
    cli.add_argument("--from-report",type=Path)
    cli.add_argument("--status",choices=("UNKNOWN","UNSAT"),default="UNKNOWN")
    cli.add_argument("--solver",default="cadical195")
    cli.add_argument("--budget",type=int,default=2000)
    cli.add_argument("--certificate",type=Path)
    cli.add_argument("--proof-root",type=Path)
    cli.add_argument("--out",type=Path)
    cli.add_argument("--neighborhood-cuts",action="store_true")
    cli.add_argument("--degree-profiles",action="store_true")
    cli.add_argument("--clique-cuts",action="store_true")
    cli.add_argument("--signed-gram",action="store_true")
    cli.add_argument("--maximal-core",action="store_true",
                     help="select maximum core edge count in either color and a maximum-degree universal point among the three centers")
    a=cli.parse_args()
    if a.n==27:
        path=Path(__file__).with_name("nine-certificates")/"n27-r3-b0000-f0"/"blocks.json"
        seed=json.loads(path.read_text())
        s=lib["State"](27)
        # Withhold blocks to exercise candidate generation and exact coverage.
        for i,(t,c) in enumerate(seed):
            if i%5:
                s.block(t,int(c))
        assert solve(s,[(6,7)]*27,a.solver,a.budget)[0]=="SAT"
        reference={tuple(sorted(t)):int(c) for t,c in seed}
        edge_colors={p:c for t,c in reference.items() for p in combinations(t,2)}
        for modulus in (2,3,5):
            partial=lib["State"](27)
            for j,(t,c) in enumerate(seed):
                if j%modulus==0:
                    partial.block(t,int(c))
            partial.propagate([(6,7)]*27)
            assert all(reference.get(t)==c for t,c in partial.blocks.items())
            assert all(not partial.g[1-c][u]>>v&1 for (u,v),c in edge_colors.items())
        anchored=lib["State"](27)
        for j,(t,c) in enumerate(seed):
            if j%4 or any(v<3 for v in t):
                anchored.block(t,int(c))
        ds=[sum(v in t and c for t,c in seed) for v in range(27)]
        population=tuple(ds.count(i) for i in range(11))
        bounds=[(x,x) for x in ds[:3]]+[(6,7)]*24
        anchored.propagate(bounds)
        assert solve(anchored,bounds,a.solver,a.budget,neighborhoods=True,profiles=[population],gram=True)[0]=="SAT"
        print("order 27 propagation controls agree with the full witness")
        sys.exit()
    cases=list(lib["types"]["cases"](a.n,a.links))
    ids=list(range(len(cases))) if a.cases is None else a.cases
    if a.from_report:
        table=json.loads(a.from_report.read_text())
        ids=[i for i in ids if table[str(i)][0]==a.status]
    assert not a.certificate or len(ids)==1
    assert not (a.certificate and a.proof_root)
    assert not a.signed_gram or a.degree_profiles
    profiles=lib["degree_profiles"](a.n)
    results={}
    for i in ids:
        try:
            s,bounds=lib["prepare"](a.n,a.links,cases[i],profiles)
            if a.maximal_core:
                if a.links==3 and sum(shape=="star" for shape,word in cases[i])>1:
                    raise lib["Impossible"]("triangle has five common neighbors without fourteen pairs")
                d=max(hi for lo,hi in bounds[:3])
                for x in range(3,6):
                    if all(y==x or s.g[1][x]>>y&1 for y in range(6)):
                        bounds[x]=(bounds[x][0],min(bounds[x][1],d))
            s.propagate(bounds)
            dest=a.proof_root/f"n{a.n}-links{a.links}-case{i}" if a.proof_root else a.certificate
            outcome,count=solve(s,bounds,a.solver,a.budget,dest,a.neighborhood_cuts,
                                profiles if a.degree_profiles else None,a.clique_cuts,a.signed_gram,
                                a.links if a.maximal_core else None)
        except lib["Impossible"] as e:
            outcome,count=str(e),0
        results[i]=[outcome,count]
        if len(ids)<15:
            print(i,outcome,count,flush=True)
    print(a.n,a.links,dict(Counter(v[0] for v in results.values())),flush=True)
    if a.out:
        a.out.write_text(json.dumps(results,separators=(",",":"))+"\n")
