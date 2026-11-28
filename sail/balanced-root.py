"""Integer relaxation around one red block of a balanced sail-free STS(37)."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product, permutations
from pathlib import Path
import sys

if "--replay" in sys.argv:
    sys.argv[1:]=["--global","--links","--marked","--meet-only","--all-types","--replay"]

for directory in (".sail-sat", ".sail-deps"):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / directory))
if "--replay" not in sys.argv:
    import numpy as np
from fractions import Fraction
import math
import json
from functools import lru_cache

LABELS=(0,1,2,4,6) if "--wide" in sys.argv else (0,1,2,4)
AB=[(0,b) for b in (0,2,4,6,8)]+[(1,1)]+[(a,0) for a in LABELS if a>=2]


def integer_proof(matrix,target):
    """Branch on fractional counts. Verify each infeasible leaf by integer arithmetic."""
    from scipy.optimize import linprog
    n=matrix.shape[1]
    nodes=0
    def search(branches):
        nonlocal nodes
        nodes+=1
        # Encode sign*x <= bound by one nonnegative slack.
        r=len(branches)
        mat=np.zeros((len(target)+r,n+r),dtype=int)
        mat[:len(target),:n]=matrix
        rhs=list(target)
        for i,(j,sign,bound) in enumerate(branches):
            mat[len(target)+i,j]=sign
            mat[len(target)+i,n+i]=1
            rhs.append(bound)
        rhs=np.asarray(rhs,dtype=int)
        relax=linprog(np.zeros(n+r),A_eq=mat,b_eq=rhs,method="highs")
        if relax.status==2:
            dual=linprog(-rhs,A_ub=mat.T,b_ub=np.zeros(n+r),
                         bounds=(-1,1),method="highs")
            assert dual.success
            fs=[Fraction(float(x)).limit_denominator(100000) for x in dual.x]
            denom=math.lcm(*(f.denominator for f in fs))
            y=np.array([int(f*denom) for f in fs],dtype=object)
            assert y@rhs>0 and max(y@mat)<=0
            return False
        assert relax.success
        x=relax.x[:n]
        distance=abs(x-np.rint(x))
        if max(distance)<1e-7:
            assert np.all(matrix@np.rint(x)==target)
            return True
        # A maximally fractional variable with small current value tends to
        # distinguish alternatives in a small type bucket.
        cand=np.flatnonzero(distance>=max(distance)-1e-7)
        j=int(cand[np.argmin(x[cand])])
        floor=math.floor(x[j])
        return (search(branches+[(j,1,floor)]) or
                search(branches+[(j,-1,-floor-1)]))
    possible=search([])
    print("exact integer search",possible,"nodes",nodes,flush=True)
    return possible


def feasible(matrix, target, keys):
    # Phase I: maximize minus the sum of artificial variables, starting with
    # an artificial basis. The artificial columns retain the row operations.
    m,n=matrix.shape
    tab=np.column_stack((matrix,np.eye(m),target)).astype(float)
    cost=np.r_[np.zeros(n),-np.ones(m),0.]
    cost+=tab.sum(axis=0)
    basis=np.arange(n,n+m)
    for _ in range(20000):
        entering=np.flatnonzero(cost[:-1] > 1e-7)
        if not len(entering):
            if cost[-1]<1e-6:
                x=np.zeros(n+m)
                x[basis]=tab[:,-1]
                assert max(abs(matrix@x[:n]-target))<1e-5 and min(x)>-1e-5
                return True
            y=[Fraction(float(z+1)).limit_denominator(10000) for z in cost[n:n+m]]
            # cost = c - y_basis*A; the row multiplier for the residual has
            # nonpositive product with all original columns at an optimum.
            assert sum(v*t for v,t in zip(y,target.tolist()))>0
            assert all(sum(y[i]*int(matrix[i,j]) for i in np.flatnonzero(matrix[:,j]))<=0
                       for j in range(n))
            if "--dual" in sys.argv:
                print({str(k):str(v) for k,v in zip(keys,y) if v})
            return False
        e=entering[0]  # Bland's rule
        eligible=np.flatnonzero(tab[:,e]>1e-7)
        ratios=tab[eligible,-1]/tab[eligible,e]
        tied=eligible[ratios<=min(ratios)+1e-8]
        r=tied[np.argmin(basis[tied])]
        tab[r]/=tab[r,e]
        pivot=tab[r].copy()
        col=tab[:,e].copy()
        col[r]=0
        tab-=np.outer(col,pivot)
        cost-=cost[e]*pivot
        basis[r]=e
    raise ArithmeticError("phase-I pivot limit")


def canonical(rows,k):
    return min(tuple(sorted(sum(((r>>p)&1)<<i for i,p in enumerate(perm)) for r in rows))
               for perm in permutations(range(k)))


def double_count(col,rows,k,c):
    forward=canonical(rows,k)
    backward=canonical([sum((((r>>t)&1)^(1-c))<<i for i,r in enumerate(rows))
                        for t in range(k)],k)
    col["global","flags",k,c,forward]+=1
    col["global","flags",k,c,backward]-=1


def smaller(edge_labels,order):
    lookup=dict(zip(((0,1),(0,2),(1,2)),edge_labels))
    return tuple(lookup[tuple(sorted((order[i],order[j])))] for i,j in combinations(range(3),2))


@lru_cache(maxsize=None)
def block_orders(labels,common):
    choices=[p for p in permutations(range(3)) if not common or p[0]==0]
    least=min(smaller(labels,p) for p in choices)
    return least,[p for p in choices if smaller(labels,p)==least]


@lru_cache(maxsize=None)
def marked(L,K,rows,common):
    l,ps=block_orders(L,common)
    k,qs=block_orders(K,common)
    d=int(common)
    entries=min(tuple((rows[i-d]>>(j-d))&1 for i in q[d:] for j in p[d:])
                for p in ps for q in qs)
    return l,k,entries


def label_flag(col,L,K,rows,c,common):
    if "--observers-only" in sys.argv or ("--meet-only" in sys.argv and not common) or (
            "--disjoint-only" in sys.argv and common):
        return
    k=len(rows)
    trans=tuple(sum((((r>>j)&1)^(1-c))<<i for i,r in enumerate(rows)) for j in range(k))
    f=marked(L,K,tuple(rows),common)
    b=marked(K,L,trans,common)
    col["global","marked",k,c,f]+=1
    col["global","marked",k,c,b]-=1


def allowed_observers(K, observations):
    counts=Counter(observations)
    bounds={0:10-sum(K),7:0}
    for (i,j),a in zip(combinations(range(3),2),K):
        bounds[(1<<i)|(1<<j)]=8-a
        for t in (i,j):
            bounds[1<<t]=bounds.get(1<<t,0)+a
    return all(n<=bounds[p] for p,n in counts.items())


def solve(labels,only_matrix=False,link_types=None):
    root = range(3)
    edge = dict(zip(combinations(root, 2), labels))
    # Outside types use the three bits of their red adjacency to the root block.
    size = {0: 10-sum(labels)}
    for (i,j), a in edge.items():
        size[1<<i | 1<<j] = 8-a
    for i in root:
        size[1<<i] = sum(a for e,a in edge.items() if i in e)
    types = [s for s in size if size[s]]
    cols, rhs = [], {}
    def red(s,t):
        return (s >> t) & 1
    def add(col):
        cols.append(col)
    def pair(s,t):
        return ("pair", min(s,t), max(s,t))
    for s,t in combinations_with_replacement(types,2):
        rhs[pair(s,t)] = size[s]*size[t] if s!=t else size[s]*(size[s]-1)//2
    for s,t in product(types,root):
        rhs["match",s,t] = size[s]
        rhs["a",s,t] = rhs["b",s,t] = 0
        rhs["num",s,t] = size[s]
        if s.bit_count()==1:
            rhs["pairedWitness",s,t]=0
        if link_types:
            for a in LABELS:
                rhs["matchedLabel",s,t,a]=0
    for s in types:
        rhs["inc",s,1] = size[s]*(9-s.bit_count())
        rhs["inc",s,0] = size[s]*(6+s.bit_count())
    for t in root:
        rhs["rootA",t] = 36 - sum(a for e,a in edge.items() if t in e)
        rhs["rootB",t] = 72
        for q in root:
            if q!=t:
                rhs["rootPairB",q,t] = 0
                rhs["rootChoice",q,t] = 1
                a=edge[min(q,t),max(q,t)]
                rhs["rootPairA",q,t] = a
                for b in ((0,2,4,6,8) if a==0 else ((1,) if a==1 else (0,))):
                    add(Counter({("rootPairB",q,t):-b,("rootChoice",q,t):1}))

    def pair_stats(col, s, root_vertex, block_color, other_colors):
        # A(t,x) counts same-color blocks through x with sole match x from t.
        # B(x,t) counts opposite-color blocks through x with one match from t.
        c = red(s, root_vertex)
        matches = sum(u == block_color for u in other_colors)
        if block_color == c and matches == 0:
            col["a",s,root_vertex] += 1
        if block_color != c and matches == 1:
            col["b",s,root_vertex] += 1
    for S in combinations_with_replacement(types,3):
        if any(S.count(s)>size[s] for s in S):
            continue
        columns=[sum(red(s,t) for s in S) for t in root]
        for c in (0,1):
            if c and 3 in columns:
                continue
            if not c:
                if 0 in columns:
                    continue
                if sum(s.bit_count()==1 for s in S)+columns.count(2)!=1:
                    continue
            col=Counter(pair(s,u) for s,u in combinations(S,2))
            double_count(col,S,3,c)
            for i,s in enumerate(S):
                col["inc",s,c]+=1
                for t in root:
                    pair_stats(col,s,t,c,[red(z,t) for j,z in enumerate(S) if j!=i])
            if link_types and "--marked" in sys.argv and "--meet-only" not in sys.argv:
                reads=[sum((red(z,t)^(1-c))<<i for i,z in enumerate(S)) for t in root]
                for K in set(p for L in link_types for p in permutations(L)):
                    if allowed_observers(K,reads):
                        cp=col.copy()
                        label_flag(cp,labels,K,S,c,False)
                        add(cp)
            else:
                add(col)
    for q in root:
        for s,u in combinations_with_replacement(types,2):
            c=red(s,q)
            if c!=red(u,q) or (s==u and size[s]<2):
                continue
            if c and (s & u & ~(1<<q)):
                continue
            col=Counter({pair(s,u):1})
            small=[sum(red(v,t)<<i for i,t in enumerate(j for j in root if j!=q))
                   for v in (s,u)]
            double_count(col,small,2,c)
            if not c:
                mixed_rows=sum(v.bit_count()==1 for v in small)
                mixed_cols=(small[0]^small[1]).bit_count()
                col["global","opposingWitnesses"]+=mixed_rows*mixed_cols
            for z,other in [(s,u),(u,s)]:
                col["match",z,q]+=1
                for t in root:
                    if t!=q:
                        pair_stats(col,z,t,c,[1,red(other,t)])
            # B(q,t) on root pairs: a blue block at q, mixed from t.
            # In the sum of b_{x,t} centered at t, this contributes once for q.
            if not c:
                for t in root:
                    if t!=q and red(s,t)!=red(u,t):
                        col["rootB",t]+=1
                        col["rootPairB",q,t]+=1
                        for z in (s,u):
                            if z.bit_count()==1:
                                col["pairedWitness",z,t]+=1
            else:
                for t in root:
                    if t!=q and not red(s,t) and not red(u,t):
                        col["rootPairA",q,t]+=1
            if not link_types:
                add(col)
            else:
                # The two edges to q are contained in this very block.
                for a,d,f in set(p for L in link_types for p in permutations(L)):
                    if s==u and a>d and "--marked" not in sys.argv:
                        continue
                    cp=col.copy()
                    if "--marked" in sys.argv:
                        obs=[c|((red(s,t)^(1-c))<<1)|((red(u,t)^(1-c))<<2)
                             for t in root if t!=q]
                        if not allowed_observers((a,d,f),obs):
                            continue
                        order=(q,)+tuple(t for t in root if t!=q)
                        label_flag(cp,smaller(labels,order),(a,d,f),small,c,True)
                    cp["matchedLabel",s,q,a]+=1
                    cp["matchedLabel",u,q,d]+=1
                    cp["global","linkShape",tuple(sorted((a,d,f))),c]+=1
                    add(cp)
    for s,t in product(types,root):
        for a,b in AB:
            if s.bit_count()==1:
                if red(s,t) and a==0:
                    continue
                if not red(s,t) and a>1:
                    continue
            col=Counter({("a",s,t):-a,("b",s,t):-b,("num",s,t):1,
                         ("rootA",t):a,("rootB",t):b})
            if s.bit_count()==1 and a==1:
                col["pairedWitness",s,t]-=1
            if link_types:
                col["matchedLabel",s,t,a]-=1
            # Count each ordered pair (t,x) as the transversal at t varies.
            # Eight matching-color transversals and nine opposite-color ones avoid x.
            h=s.bit_count()
            if red(s,t):
                col["global","same",a,b,h]+=1
            else:
                col["global","opp",a,h]+=1
                col["global","oppB",a,b]+=1
            add(col)
    if only_matrix:
        return cols,rhs
    keys=list(rhs)
    matrix=np.array([[col[k] for col in cols] for k in keys],dtype=int)
    target=np.array([rhs[k] for k in keys])
    n=len(cols)
    if link_types:
        from scipy.optimize import linprog
        relax=linprog(np.zeros(n),A_eq=matrix,b_eq=target,method="highs")
        assert relax.status in (0,2)
        possible=relax.success
    else:
        possible=feasible(matrix,target,keys)
    print(labels, "LP feasible",possible, flush=True)
    if "--certify" in sys.argv and possible and labels in ((1,1,2),(1,2,2)):
        integer_proof(matrix,target)
    if "--integer" in sys.argv and possible:
        from scipy.optimize import Bounds, LinearConstraint, milp
        cs=LinearConstraint(matrix,target,target)
        ip=milp(np.zeros(n),integrality=np.ones(n),bounds=Bounds(0,np.inf),
                constraints=cs,options={"time_limit":60.0})
        print(labels, "IP",ip.status,flush=True)
        if ip.x is not None:
            assert np.all(matrix@np.rint(ip.x)==target)


if __name__ == "__main__":
    profiles=[s for s in combinations_with_replacement(LABELS,3)
              if sum(s)<=(6 if "--wide" in sys.argv else 5)]
    excluded={(0,1,2),(0,1,4),(1,1,2),(1,2,2)}
    if "--global" not in sys.argv:
        for labels in profiles:
            if "--local-links" in sys.argv:
                if labels not in excluded:
                    solve(labels,link_types=[p for p in profiles if p not in excluded])
            else:
                solve(labels)
    else:
        # Normalize to one unit of total block mass. An actual coloring gives
        # a feasible rational solution by summing its counts over all 222 roots.
        from collections import defaultdict
        rows=defaultdict(dict)
        targets={}
        variables=0
        weights=[]
        if "--all-types" not in sys.argv:
            profiles=[p for p in profiles if p not in excluded]
        for labels in profiles:
            allowed=profiles
            use_links="--links" in sys.argv
            cols,rhs=solve(labels,True,allowed if use_links else None)
            w=variables; variables+=1
            weights.append(w)
            for k,v in rhs.items():
                rows[labels,k][w]=-v
            for a in labels:
                e=("global","edge",a)
                rows[e][w]=rows[e].get(w,0)-2
                if a==1:
                    witness=("global","opposingWitnesses")
                    rows[witness][w]=rows[witness].get(w,0)-4
            if use_links:
                # A block meets 24 other blocks of its color and 27 opposite ones.
                rows["global","linkShape",labels,1][w]=-24
                rows["global","linkShape",labels,0][w]=-27
            for col in cols:
                for k,v in col.items():
                    if v:
                        rows[k if k[0]=="global" else (labels,k)][variables]=v
                variables+=1
        for a,b in AB:
            # One unit is one ordered edge of label a with B(x,t)=b.
            v=variables; variables+=1
            rows["global","edge",a][v]=1
            rows["global","same",a,b,1][v]=-a
            rows["global","same",a,b,2][v]=-(8-a)
            rows["global","oppB",a,b][v]=-9
            for h,z in enumerate(((8+a-b)//2,b,(10-a-b)//2)):
                rows["global","opp",a,h][v]=-z
        rows["mass"]={w:1 for w in weights}
        targets["mass"]=1
        proofpath=Path(__file__).with_name("order37-certificate.json")
        if "--replay" in sys.argv:
            receipt=json.loads(proofpath.read_text(encoding="utf-8"))
            if not isinstance(receipt, dict):
                raise SystemExit("Certificate must be a JSON object mapping row names to integer weights.")
            mass_key = repr("mass")
            if mass_key not in receipt:
                raise SystemExit("Certificate has no root-mass weight.")
            names={repr(k):k for k in rows}
            residual=[0]*variables
            for name,value in receipt.items():
                if name not in names:
                    raise SystemExit(f"Certificate contains an unknown row {name!r}.")
                if type(value) is not int:
                    raise SystemExit(f"Certificate weight for row {name!r} must be an integer.")
                for j,coeff in rows[names[name]].items():
                    residual[j]+=value*coeff
            mass = receipt[mass_key]
            max_column = max(residual)
            bound = 336 * max(0, max_column)
            if mass <= bound:
                raise SystemExit(f"Certificate fails the strict bound. Root-mass weight {mass} must exceed {bound}.")
            print("integer replay",len(receipt),"rows used",variables,"columns checked",
                  "maximum column",max_column,"mass",mass)
            sys.exit(0)
        from scipy.sparse import coo_matrix
        from scipy.optimize import linprog
        ii=[];jj=[];vv=[]
        for i,r in enumerate(rows.values()):
            for j,v in r.items():
                if v:
                    ii.append(i);jj.append(j);vv.append(v)
        matrix=coo_matrix((vv,(ii,jj)),shape=(len(rows),variables)).tocsc()
        target=np.array([targets.get(k,0) for k in rows])
        res=linprog(np.zeros(variables),A_eq=matrix,b_eq=target,method="highs")
        print("global",res.message,flush=True)
        if res.success:
            print([(p,round(res.x[w],6)) for p,w in zip(profiles,weights) if res.x[w]>1e-8])
        elif res.status==2 and "--proof" in sys.argv:
            from scipy.sparse import hstack
            # Find a short separating combination. Only strictly exact integer
            # tests after reconstruction establish the asserted infeasibility.
            m=matrix.shape[0]
            bounds=[(0,None)]*(2*m)
            mi=list(rows).index("mass")
            bounds[mi]=(1,1)
            bounds[m+mi]=(0,0)
            dual=linprog(np.ones(2*m),A_ub=hstack((matrix.T,-matrix.T)),
                         b_ub=np.zeros(variables),bounds=bounds,method="highs")
            assert dual.success,dual.message
            y=dual.x[:m]-dual.x[m:]
            ints=[round(float(v)*1000000000) for v in y]
            residual=[0]*variables
            for weight,row in zip(ints,rows.values()):
                if weight:
                    for j,v in row.items():
                        residual[j]+=weight*v
            print("dual nonzero",np.count_nonzero(y),"max coefficient digits",
                  len(str(max(map(abs,ints)))),"max residual",max(residual),flush=True)
            # A coloring normalized by its 222 root blocks supplies precisely
            # 1 root + 6 root choices + 221 other blocks + 102 outside-to-root
            # pair labels + 6 ordered edges per root on average.
            assert ints[mi] > 336*max(0,max(residual))
            print("integer certificate checked",m,variables,"rhs",ints[mi],flush=True)
            if "--save" in sys.argv:
                proofpath.write_text(json.dumps({repr(k):v for k,v in zip(rows,ints) if v},
                                    indent=1,sort_keys=True)+"\n",encoding="utf-8")
