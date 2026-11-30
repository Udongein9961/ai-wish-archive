"""Exact blue-block projection plus the six red root stars, without external red blocks."""
import argparse
import gzip
import json
import runpy
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path

HERE=Path(__file__).resolve().parent
for deps in (".sail-deps",".sail-sat"):sys.path.insert(0,str(HERE.parent/deps))
from pysat.card import CardEnc, ITotalizer
from pysat.formula import IDPool
from pysat.solvers import Solver

proof=runpy.run_path(str(HERE/"six-clique-proofbook.py"))
def formula(free,width=6,blue_range=(6,10),labels=None,extra_red=0,endpoint=False,red_cover=False,
            sixth=False,hidden_degree=7,signature_cap=3,red_anchors=(),maximum_codegree=None,populations=None,
            exterior_codegree=False,unique_red=False):
    full=(1<<width)-1
    private=[m for m in range(1<<width) if m.bit_count()==2];pcount=len(private)
    masks=private+free
    K=range(width);V=range(len(masks));pairs=list(combinations(V,2))
    six_point=pcount+width
    if sixth:assert free[:width+1]==[1<<k for k in K]+[full]
    t=(width+len(masks)-1)//2
    pool=IDPool();cnf=[]
    def card(xs,lower=0,upper=None):
        if lower>len(xs) or upper is not None and upper<0:cnf.append([]);return
        if lower>0:
            if lower==1:cnf.append(list(xs))
            else:cnf.extend(CardEnc.atleast(xs,bound=lower,vpool=pool).clauses)
        if upper is not None and upper<len(xs):
            cnf.extend(CardEnc.atmost(xs,bound=upper,vpool=pool).clauses)
    edge={p:pool.id() for p in pairs}
    if labels is not None:
        for p,v in edge.items():labels[v]=("edge",*p)
    def B(x,y):return edge[tuple(sorted((x,y)))]
    selected={p:[] for p in pairs}
    selected_red={p:[] for p in pairs}
    redmatch={(k,x):[] for k in K for x in range(pcount,len(masks)) if masks[x]>>k&1}
    bluematch={(k,x):[] for k in K for x in V if not masks[x]>>k&1}
    for x,y in pairs:
        if x<pcount<=y and masks[x]&masks[y]==masks[x]:cnf.append([B(x,y)])
        for k in K:
            if x>=pcount and masks[x]&masks[y]==1<<k:
                l=pool.id();redmatch[k,x].append(l);redmatch[k,y].append(l)
                selected_red[x,y].append(l)
                if labels is not None:labels[l]=("redroot",k,x,y)
                if sixth and (x,y)==(pcount+k,six_point):cnf.append([l])
                cnf.append([-l,-B(x,y)])
                for z in V:
                    if z not in (x,y) and masks[z]>>k&1:cnf.append([-l,B(x,z),B(y,z)])
            if not (masks[x]|masks[y])>>k&1:
                l=pool.id();selected[x,y].append(l)
                if labels is not None:labels[l]=("blueroot",k,x,y)
                bluematch[k,x].append(l);bluematch[k,y].append(l)
                for z in V:
                    if z not in (x,y) and not masks[z]>>k&1:cnf.append([-l,-B(x,z),-B(y,z)])
    for ls in list(redmatch.values())+list(bluematch.values()):card(ls,1,1)
    for x,y,z in combinations(V,3):
        if masks[x]|masks[y]|masks[z]!=full:continue
        if x>=pcount and (masks[x]&masks[y]&masks[z]).bit_count()>=2:continue
        l=pool.id()
        if labels is not None:labels[l]=("blue",x,y,z)
        for p in combinations((x,y,z),2):selected[p].append(l)
        for w in V:
            if w not in (x,y,z):cnf.append([-l,-B(x,w),-B(y,w),-B(z,w)])
    for p,ls in selected.items():
        e=edge[p];cnf.append([-e]+ls)
        for l in ls:cnf.append([e,-l])
        card(ls,upper=1)
    if extra_red or red_anchors or red_cover or sixth:
        # Private points completing consecutive disjoint root pairs.
        assert 0<=extra_red<=width//2
        anchors={private.index(3<<(2*j)) for j in range(extra_red)}
        anchors.update(red_anchors)
        if sixth:anchors.add(six_point)
        for tri in combinations(V,3):
            x,y,z=tri
            if (not red_cover and not anchors.intersection(tri)) or masks[x]&masks[y]&masks[z]:continue
            if sixth and six_point in tri and any(y<six_point for y in tri):continue
            if any(a<pcount<=b and masks[a]&masks[b]==masks[a] for a,b in combinations(tri,2)):continue
            l=pool.id()
            if labels is not None:labels[l]=("red",x,y,z)
            for a,b in combinations(tri,2):
                cnf.append([-l,-B(a,b)]);selected_red[a,b].append(l)
            for w in V:
                if w not in tri:cnf.append([-l,B(x,w),B(y,w),B(z,w)])
        for (x,y),ls in selected_red.items():
            if unique_red or ((extra_red or red_anchors or sixth) and
                              (not red_cover or x in anchors or y in anchors)):
                card(ls,upper=1)
            if red_cover or x in anchors or y in anchors:cnf.append([B(x,y)]+ls)
    for x,m in enumerate(masks):
        s=m.bit_count()
        card([B(x,y) for y in V if y!=x],2*blue_range[0]-width+s,2*blue_range[1]-width+s)
    if sixth:
        lo,hi=hidden_degree if isinstance(hidden_degree,tuple) else (hidden_degree,hidden_degree)
        card([B(six_point,y) for y in V if y!=six_point],2*(t-hi),2*(t-lo))
        for y in V:
            if y>six_point and masks[y].bit_count()==signature_cap:cnf.append([B(six_point,y)])
    if populations is not None:
        visible=Counter(width-1+sum(m>>k&1 for m in free)//2 for k in K)
        options=[p for p in populations if all(p[d]>=q for d,q in visible.items())]
        if not options:
            cnf.append([])
            return cnf
        classes={d:[] for d in range(t-blue_range[1],t-blue_range[0]+1) if any(p[d]>visible[d] for p in options)}
        def thresholds(values):
            if not values:return []
            with ITotalizer(lits=values,ubound=len(values)-1,top_id=pool.top) as handle:
                pool.top=handle.top_id
                cnf.extend(handle.cnf.clauses)
                return handle.rhs[:]
        def exactly(flag,counts,k):
            positive,negative=counts
            if not 0<=k<=len(positive):cnf.append([-flag]);return
            if k<len(positive):cnf.append([-flag,-positive[k]])
            if k:cnf.append([-flag,-negative[len(positive)-k]])
        def counters(values):
            return thresholds(values),thresholds([-v for v in values])
        for x in V:
            degrees=[]
            counts=counters([B(x,y) for y in V if y!=x])
            for d,flags in classes.items():
                outside_blue=2*(t-d)-width+masks[x].bit_count()
                if not 0<=outside_blue<len(V):continue
                if sixth and x==six_point and isinstance(hidden_degree,int) and d!=hidden_degree:continue
                flag=pool.id();degrees.append(flag);flags.append(flag)
                exactly(flag,counts,outside_blue)
            cnf.append(degrees)
        counts={d:counters(flags) for d,flags in classes.items()}
        selectors=[]
        for p in options:
            flag=pool.id();selectors.append(flag)
            for d,group in counts.items():exactly(flag,group,p[d]-visible[d])
        cnf.append(selectors)
    for k in K:
        d=width-1+sum(m>>k&1 for m in free)//2
        red_cap=d if maximum_codegree is None else min(d,maximum_codegree)
        blue_cap=t-d if maximum_codegree is None else min(t-d,maximum_codegree)
        for x,m in enumerate(masks):
            if m>>k&1:
                card([-B(x,y) for y in V if y!=x and masks[y]>>k&1],
                     upper=red_cap+1-m.bit_count())
            else:
                card([B(x,y) for y in V if y!=x and not masks[y]>>k&1],upper=blue_cap)
            if endpoint:
                rset=[y for y in V if y!=x and masks[y]>>k&1]
                eqs=[(-B(x,y) if y in rset else B(x,y)) for y in V if y!=x]
                upper=(2*t-width-m.bit_count()+2-len(rset) if m>>k&1
                       else width-m.bit_count()+len(rset))
                card(eqs,upper=upper)
    if exterior_codegree:
        assert maximum_codegree is not None
        for x,y in pairs:
            known_red=(masks[x]&masks[y]).bit_count()
            known_blue=width-(masks[x]|masks[y]).bit_count()
            for color,known in ((1,known_blue),(-1,known_red)):
                guard=-color*B(x,y)
                cap=maximum_codegree-known
                if cap<0:
                    cnf.append([guard]);continue
                if cap>=len(V)-2:continue
                flags=[]
                for z in V:
                    if z in (x,y):continue
                    flag=pool.id();flags.append(flag)
                    cnf.append([flag,-color*B(x,z),-color*B(y,z)])
                for clause in CardEnc.atmost(flags,bound=cap,vpool=pool).clauses:
                    cnf.append([guard,*clause])
    return cnf

def positive_control(extra_red,endpoint,red_cover,hidden=False,unique_red=False):
    blocks=json.loads((HERE/"nine-certificates"/"n27-r3-b0000-f0"/"blocks.json").read_text())
    block={tuple(sorted(b)):int(c) for b,c in blocks}
    pair={p:(t,c) for t,c in block.items() for p in combinations(t,2)}
    for root_color in (0,1):
        if hidden:
            clique=next(q for size in (5,4) for q in combinations(range(27),size)
                        if all(pair[p][1]==root_color for p in combinations(q,2)))
            K,z=clique[:-1],clique[-1]
        else:K=next(q for q in combinations(range(27),4) if all(pair[p][1]==root_color for p in combinations(q,2)))
        width=len(K)
        masks=[m for m in range(1<<width) if m.bit_count()==2]
        outer=[]
        for m in masks:
            a,b=[v for j,v in enumerate(K) if m>>j&1]
            outer.append(next(v for v in pair[a,b][0] if v not in (a,b)))
        ordered=[]
        if hidden:
            for k in K:
                t,c=pair[tuple(sorted((k,z)))];assert c==root_color
                ordered.append(next(v for v in t if v not in (k,z)))
            ordered.append(z)
        free=ordered+sorted(set(range(27))-set(K)-set(outer)-set(ordered));outer+=free
        def signature(v):
            return sum(1<<j for j,x in enumerate(K) if pair[tuple(sorted((v,x)))][1]==root_color)
        assert [signature(v) for v in outer[:len(masks)]]==masks
        blue_deg=[sum(c!=root_color for t,c in block.items() if v in t) for v in range(27)]
        hidden_degree=13-blue_deg[z] if hidden else 7
        signature_cap=max(signature(v).bit_count()+int(pair[tuple(sorted((v,z)))][1]==root_color)
                          for v in free[len(ordered):]) if hidden else 3
        labels={};cnf=formula(list(map(signature,free)),width,(min(blue_deg),max(blue_deg)),labels,
                             extra_red,endpoint,red_cover,hidden,hidden_degree,signature_cap,
                             unique_red=unique_red)
        assumptions=[]
        for v,(tag,*args) in labels.items():
            if tag=="edge":
                yes=pair[tuple(sorted(outer[x] for x in args))][1]!=root_color
            else:
                pts=[K[args[0]]]+[outer[x] for x in args[1:]] if tag.endswith("root") else [outer[x] for x in args]
                yes=block.get(tuple(sorted(pts)))==(root_color if tag in ("redroot","red") else 1-root_color)
            assumptions.append(v if yes else -v)
        with Solver(name="minisat22",bootstrap_with=cnf) as s:assert s.solve(assumptions=assumptions)
        print("order-27 control",root_color,K,len(assumptions),"fixed blue edges/blocks and red stars")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path);p.add_argument("--book",type=Path)
    p.add_argument("--control",action="store_true")
    p.add_argument("--hidden-control",action="store_true")
    p.add_argument("--replay",action="store_true");p.add_argument("--budget",type=int,default=300000)
    p.add_argument("--sevens",type=int);p.add_argument("--slice",nargs=2,type=int,default=(0,1))
    p.add_argument("--limit",type=int)
    p.add_argument("--quiet",action="store_true")
    p.add_argument("--extra-red",type=int,default=0)
    p.add_argument("--endpoint",action="store_true")
    p.add_argument("--red-cover",action="store_true",help="require a red supporting triangle for each red pair without imposing a red packing")
    args=p.parse_args()
    if args.control or args.hidden_control:positive_control(args.extra_red,args.endpoint,args.red_cover,args.hidden_control);sys.exit()
    assert args.input and args.book
    data=json.loads((HERE/"six-general-33-max7.json").read_text())["signatures"]
    cases=json.loads(args.input.read_text());done=set()
    if args.sevens is not None:
        cases=[i for i in cases if sum(m.bit_count() for m in data[i])//2-6==args.sevens]
    res,step=args.slice;assert 0<=res<step
    cases=cases[res::step]
    if args.limit:cases=cases[:args.limit]
    if args.book.exists():
        with gzip.open(args.book,"rt",encoding="ascii") as f:
            for i,trail in map(json.loads,f):
                assert i not in done and i in cases;done.add(i)
                if args.replay:proof["check"](formula(data[i],extra_red=args.extra_red,endpoint=args.endpoint,red_cover=args.red_cover),trail)
    if args.replay:print("RUP cases",len(done));sys.exit()
    for i in cases:
        if i in done:continue
        cnf=formula(data[i],extra_red=args.extra_red,endpoint=args.endpoint,red_cover=args.red_cover)
        with Solver(name="glucose4",bootstrap_with=cnf,with_proof=True) as solver:
            solver.conf_budget(args.budget);status=solver.solve_limited()
            if status is not False:
                print(i,"SAT" if status else "undecided",flush=True);continue
            trail=[]
            for step in solver.get_proof() or []:
                if step.startswith("d "):continue
                trail.append(step)
                if step=="0":break
            if not trail or trail[-1]!="0":trail.append("0")
        proof["check"](cnf,trail)
        with gzip.open(args.book,"at",encoding="ascii") as f:
            f.write(json.dumps([i,trail],separators=(",",":"))+"\n")
        done.add(i)
        if not args.quiet or len(done)%250==0:print(i,"checked",len(done),len(trail),flush=True)
    print("certified",len(done),"of",len(cases),flush=True)
