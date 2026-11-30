"""An arbitrary monochromatic triangle with six common neighbors at orders 31 and 33."""
from itertools import combinations,permutations
from pathlib import Path
from tempfile import TemporaryDirectory
import runpy,argparse
HERE=Path(__file__).resolve().parent
host=runpy.run_path(str(HERE/"orbit-search.py"))
from pysat.card import CardEnc,EncType
from pysat.formula import CNF
from pysat.solvers import Solver
E=list(combinations(range(6),2))
M=[tuple(E.index(tuple(sorted((p[i],p[j])))) for i,j in E) for p in permutations(range(6))]
def graphs(maxdeg):
    seen=set()
    for s in range(1<<15):
        if s in seen:continue
        edges=[e for i,e in enumerate(E) if s>>i&1]
        orbit={sum(1<<row[i] for i in range(15) if s>>i&1) for row in M}
        seen.update(orbit)
        if max(sum(q in e for e in edges) for q in range(6))>maxdeg:continue
        if any(all((a,b) not in edges for a,b in combinations(k,2)) for k in combinations(range(6),5)):continue
        yield s

def make(n,special):
    C=range(3);T=range(3,9);R=list(range(30,n))
    ids={}
    def anchor(edge,blocks,clause,pool):
        def fix(x,y,val):clause([edge(x,y) if val else -edge(x,y)])
        def block(x,y,z):clause([blocks[tuple(sorted((x,y,z)))]])
        reds={i:set(C)-{i}|set(T) for i in C}
        for p,(x,y) in enumerate(combinations(C,2),9):
            block(x,y,p);reds[x].add(p);reds[y].add(p)
            for t in T:fix(t,p,False)
        for x in C:
            for t in T:
                q=12+6*x+t-3
                block(x,t,q);reds[x].add(q)
        if special:
            block(0,31,32);reds[0].update((31,32))
        for x in C:
            for v in range(n):
                if v!=x:fix(x,v,v in reds[x])
        for i,j in E:
            v=edge(i+3,j+3)
            ids[i,j]=v
            options=[blocks[i+3,j+3,r] for r in (R[:1] if special else R)]
            ids["r",i,j]=options
            clause([-v,*options])
        for x in C:
            for v in range(n):
                if v==x:continue
                same=reds[x] if v in reds[x] else set(range(n))-reds[x]-{x}
                sign=1 if v in reds[x] else -1
                row=[sign*edge(v,z) for z in sorted(same-{v})]
                for c in CardEnc.atmost(row,len(same)//2,vpool=pool,encoding=EncType.seqcounter).clauses:clause(c)
        for v in range(n):
            row=[edge(v,z) for z in range(n) if z!=v]
            for sign in (1,-1):
                for c in CardEnc.atmost([sign*w for w in row],20,vpool=pool,encoding=EncType.seqcounter).clauses:clause(c)
    with TemporaryDirectory(dir=HERE) as tmp:
        path=Path(tmp)/"base"
        host["search"](n,1,0,1,extra_clauses=anchor,certificate=path)
        cnf=CNF(from_file=str(path/"formula.cnf.gz"))
    return cnf,ids

def run(n,special,solver,budget):
    cnf,ids=make(n,special); count={}
    with Solver(name=solver,bootstrap_with=cnf.clauses) as sat:
        for s in graphs(1 if n==31 or special else 3):
            positive=[e for j,e in enumerate(E) if s>>j&1]
            q=[ids[e] if s>>j&1 else -ids[e] for j,e in enumerate(E)]
            # The first used remainder can always be named 30.
            q.append(ids[("r",*positive[0])][0])
            if len(positive)==6 and all(sum(a in e for e in positive)==2 for a in range(6)):
                triangles=[k for k in combinations(range(6),3) if all(e in positive for e in combinations(k,2))]
                if len(triangles)==2:
                    for k in triangles:
                        for j,e in enumerate(combinations(k,2)):
                            q.append(ids[("r",*e)][j])
            sat.conf_budget(budget)
            ok=sat.solve_limited(assumptions=q)
            count[str(ok)]=count.get(str(ok),0)+1
            print(n,special,s,ok,sat.accum_stats()["conflicts"],flush=True)
    print("answers",count)
if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("order",type=int,choices=(31,33))
    cli.add_argument("--special",action="store_true")
    cli.add_argument("--solver",default="cadical195")
    cli.add_argument("--budget",type=int,default=50000)
    opt=cli.parse_args()
    assert opt.order==33 or not opt.special
    run(opt.order,opt.special,opt.solver,opt.budget)
