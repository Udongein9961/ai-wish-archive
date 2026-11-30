"""Bound opposite-color blocks packed wholly inside one root neighborhood."""
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
import argparse,json,runpy

HERE=Path(__file__).parent
lib=runpy.run_path(str(HERE/"two-neighborhoods.py"))
from pysat.card import CardEnc,EncType
from pysat.formula import IDPool
from pysat.solvers import Solver


def threshold(size,mask,maximum,deficit,required,profit=None,pattern_limit=None,exact_deficit=False,balanced_vertex=False,
              consume=None,dense_five=False,minimum_deficit=0,zero_cap=None,inspect_packing=None,root_triangles=False,
              opposite_degree_cap=None,near31_low=None,tight_profit=False,own_maximum=None,native_weak=None):
    pairs=list(combinations(range(2*size),2));pool=IDPool()
    unknown={};fixed={}
    for x,y in pairs:
        if x//2==y//2:
            fixed[x,y]=False
        elif (x%2)^(y%2)==int(bool(mask&lib["signed_pairs"](size).get((x//2,y//2),0))):
            unknown[x,y]=pool.id()
        else:
            fixed[x,y]=True
    f=[];through=defaultdict(list);choices=[];tri={};price={}
    for t in combinations(range(2*size),3):
        edges=list(combinations(t,2))
        if any(fixed.get(e) is False for e in edges):continue
        cost=[unknown[e] for e in edges if e in unknown]
        if len(cost)>deficit:continue
        guards=[]
        for w in range(2*size):
            if w in t:continue
            rays=[tuple(sorted((w,v))) for v in t]
            if any(fixed.get(e) is False for e in rays):continue
            guards.append([-unknown[e] for e in rays if e in unknown])
        if [] in guards:continue
        v=pool.id();choices.append(v);tri[v]=t;price[v]=len(cost)
        for e in edges:through[e].append(v)
        f.extend([[-v,e] for e in cost]);f.extend([[-v,*g] for g in guards])
    def atmost(values,cap):
        if cap<0:f.append([])
        elif cap<len(values):f.extend(CardEnc.atmost(values,bound=cap,vpool=pool,encoding=EncType.seqcounter).clauses)
    if native_weak is not None:
        assert size in (7,8) and 0<=native_weak<=2*size
        weak=[pool.id() for _ in range(2*size)]
        atmost(weak,native_weak)
        for five in combinations(range(2*size),5):
            pairs5=list(combinations(five,2))
            fixed_opp=[e for e in pairs5 if fixed.get(e) is True]
            if len(fixed_opp)>1:continue
            for miss in fixed_opp or pairs5:
                guard=[unknown[e] for e in pairs5 if e!=miss and e in unknown]
                roots=[weak[v] for v in five if v not in miss]
                # Along with the center these three vertices are universal
                # in the induced diamond. At most one universal has degree 8;
                # a degree at least 9 is already impossible there.
                if size==8:f.extend(guard+[v] for v in roots)
                else:f.extend(guard+[u,v] for u,v in combinations(roots,2))
    if near31_low is not None:
        assert size==8 and near31_low in (7,8)
        low=[pool.id() for _ in range(16)]
        atmost(low,near31_low);atmost([-v for v in low],16-near31_low)
        for x,flag in enumerate(low):
            deleted=[v for e,v in unknown.items() if x in e]
            chosen=[v for v in choices if x in tri[v]]
            # A low-red point has eight blue blocks and requires U_x >= m_x;
            # a high-red point has seven and requires m_x >= 1, U_x >= m_x-1.
            atmost([*deleted,flag],5)
            atmost([*deleted,flag,*[-v for v in chosen]],len(chosen)+1)
            f.append([flag,*deleted])
    atmost(list(unknown.values()),deficit)
    if minimum_deficit:
        atmost([-v for v in unknown.values()],len(unknown)-minimum_deficit)
    if exact_deficit:
        atmost([-v for v in unknown.values()],len(unknown)-deficit)
    for vs in through.values():atmost(vs,1)
    if opposite_degree_cap is not None:
        for x in range(2*size):
            deleted=[v for e,v in unknown.items() if x in e]
            local=[v for v in choices if x in tri[v]]
            # Each opposite block through x hits at most one other point on
            # this side, except a wholly internal block, which hits two.
            atmost([*deleted,*[-v for v in local]],len(local)+opposite_degree_cap-size+1)
    atmost([-v for v in choices],len(choices)-required)
    if profit is not None:
        atmost([*[-v for v in choices],*unknown.values()],len(choices)-profit)
        if zero_cap is not None:
            zero=[v for v in choices if price[v]==0]
            atmost([-v for v in zero],len(zero)-profit)
            waste=[v for v in choices for _ in range(max(0,price[v]-1))]
            for e,v in unknown.items():
                unused=pool.id()
                # A deleted edge outside all chosen triangles consumes one unit of the budget.
                f.append([-v,*through[e],unused]);waste.append(unused)
            atmost(waste,zero_cap-profit)
            if tight_profit:
                atmost([*[-v for v in zero],*waste],len(zero)-profit)
                single=[v for v in choices if price[v]==1]
                atmost([-v for v in single],len(single)-(required-2*zero_cap+profit))
        if balanced_vertex:
            assert profit==8 and size==8
            for x in range(16):
                deleted=[v for e,v in unknown.items() if x in e]
                local=[v for v in choices if x in tri[v]]
                atmost(deleted,4)
                atmost([*deleted,*[-v for v in local]],len(local)+1)
    if maximum<15:
        # On any five neighbors, the root color contributes at most maximum-5.
        # On any six, the opposite color contributes at most maximum.
        for k in (5,6):
            for group in combinations(range(2*size),k):
                es=list(combinations(group,2));lits=[unknown[e] for e in es if e in unknown]
                if k==5:
                    need=10-((maximum if own_maximum is None else own_maximum)-5)-sum(fixed.get(e,False) for e in es)
                    if need>0:atmost([-v for v in lits],len(lits)-need)
                else:
                    cap=maximum-sum(fixed.get(e,False) for e in es)
                    atmost(lits,cap)
    if root_triangles:
        assert maximum==13
        # The root and an own-colored edge form a triangle. Any four own-colored
        # common neighbors of that triangle must induce a perfect matching.
        # The five-set density clauses already bound their maximum degree by one.
        possible={e for e in pairs if fixed.get(e) is not True}
        for x,y in sorted(possible):
            rays={v:[tuple(sorted((v,u))) for u in (x,y)] for v in range(2*size) if v not in (x,y)}
            neighbors=[v for v,es in rays.items() if all(e in possible for e in es)]
            for q in combinations(neighbors,4):
                antecedent=[(x,y),*(e for v in q for e in rays[v])]
                disable=[unknown[e] for e in antecedent if e in unknown]
                for v in q:
                    incident=[tuple(sorted((v,w))) for w in q if w!=v]
                    if not any(fixed.get(e) is False for e in incident):
                        f.append([*disable,*[-unknown[e] for e in incident if e in unknown]])
    if dense_five:
        assert maximum==14
        anchors=[]
        for group in combinations(range(2*size),5):
            if len({x//2 for x in group})<5:continue
            es=list(combinations(group,2));available=[unknown[e] for e in es if e in unknown]
            if len(available)<9:continue
            # Nine retained edges on five different pairs witness a universal vertex of a fourteen-edge six-set.
            for retained in combinations(available,9):
                flag=pool.id();anchors.append(flag)
                f.extend([[-flag,-v] for v in retained])
        f.append(anchors)
    if inspect_packing is not None:
        return inspect_packing(f,unknown,choices,pool.top)
    if consume is not None:
        return consume(f,unknown)
    with Solver(name="cadical195",bootstrap_with=f) as sat:
        if pattern_limit is None:
            return sat.solve()
        graphs=[]
        while len(graphs)<pattern_limit:
            if not sat.solve():
                return {"complete":True,"deletions":graphs}
            model=set(sat.get_model())
            graphs.append([list(e) for e,v in unknown.items() if v in model])
            sat.add_clause([-v if v in model else v for v in unknown.values()])
        return {"complete":False,"deletions":graphs}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("size",type=int,choices=(7,8));p.add_argument("--orbits",type=Path,required=True)
    p.add_argument("--deficit",type=int,required=True);p.add_argument("--required",type=int,required=True)
    p.add_argument("--maximum",type=int,choices=(13,14,15),default=15)
    p.add_argument("--own-maximum",type=int,choices=(13,14),help="separate cap for five own-color neighbors together with the center")
    p.add_argument("--native-weak",type=int,help="at most this many own-color neighbors have own-color block degree at most seven, at a native order-31 center")
    p.add_argument("--profit",type=int)
    p.add_argument("--eligible",type=Path)
    p.add_argument("--exact-deficit",action="store_true")
    p.add_argument("--balanced-vertex",action="store_true")
    p.add_argument("--dense-five",action="store_true")
    p.add_argument("--root-triangles",action="store_true",help="impose the four-common-neighbor perfect matching at rooted triangles under the thirteen-pair bound")
    p.add_argument("--near31-low",type=int,choices=(7,8),help="number of red-degree-seven points on a blue eight-pair side of a red-degree-seven center")
    p.add_argument("--tight-profit",action="store_true",help="link the actual zero-cost block count to all wasted deletions")
    p.add_argument("--packing-cuts",action="store_true",help="apply the maximum packing on edges forced opposite by the signing")
    p.add_argument("--pattern-limit",type=int)
    p.add_argument("--limit",type=int);p.add_argument("--out",type=Path)
    a=p.parse_args();masks=[m for m,count in json.loads(a.orbits.read_text())[str(a.size)]]
    if a.eligible:
        allowed=json.loads(a.eligible.read_text());masks=[m for m in masks if allowed.get(str(m),False)]
    caps=json.loads((Path(__file__).with_name("neighborhood-zero-blocks.json")).read_text())[str(a.size)] if a.packing_cuts else {}
    result={}
    for m in masks[:a.limit]:
        cap=caps.get(str(m))
        if cap is not None and a.profit is not None and cap<a.profit:
            result[m]=False if a.pattern_limit is None else {"complete":True,"deletions":[]}
        else:
            result[m]=threshold(a.size,m,a.maximum,a.deficit,a.required,a.profit,a.pattern_limit,
                a.exact_deficit,a.balanced_vertex,dense_five=a.dense_five,zero_cap=cap,root_triangles=a.root_triangles,near31_low=a.near31_low,tight_profit=a.tight_profit,own_maximum=a.own_maximum,native_weak=a.native_weak)
    if a.pattern_limit is None:
        print(a.size,a.deficit,a.required,a.maximum,Counter(result.values()),flush=True)
    else:
        print(a.deficit,len(result),sum(len(r["deletions"]) for r in result.values()),
              sum(not r["complete"] for r in result.values()),"hit the cap",flush=True)
    if a.out:a.out.write_text(json.dumps(result)+"\n")
