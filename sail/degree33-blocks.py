"""Certify degree profile exclusions by counting actual colored blocks per degree class."""
import itertools
import math
from collections import Counter
from pathlib import Path
import sys
import json
import subprocess
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/".sail-sat"))
import numpy as np
from scipy.optimize import linprog


def profiles(order):
    if order==31:
        lines=subprocess.check_output(["node",str(Path(__file__).with_name("order31-neighbors.cjs")),
                                       "--profiles"],text=True)
        for line in lines.splitlines():
            yield {int(i):n for i,n in json.loads(line).items()}
        return
    for k3,k2 in itertools.product(range(2),range(9)):
        for k1 in range(34-k3-k2):
            k=k1+k2+k3
            A,B,C=k1+2*k2+3*k3,k1+4*k2+9*k3,k1+8*k2+27*k3
            if min(6336+288*A-450*B-36*C+10*A*A,
                   6336+(594-18*k)*A-486*B-36*C+10*A*A)<0:
                continue
            for i,j,l in itertools.product(range(k1+1),range(k2+1),range(k3+1)):
                counts=(l,j,i,33-k,k1-i,k2-j,k3-l)
                X=sum(v*n for v,n in zip(range(-3,4),counts))
                if X%3 or X<0 or (not X and counts>counts[::-1]):
                    continue
                yield {8+v:n for v,n in zip(range(-3,4),counts) if n}


def test(N,extend=None,inspect_model=None):
    G=tuple(N)
    order=sum(N.values())
    through=(order-1)//2
    all_blocks=order*(order-1)//6
    red_blocks=sum(i*N[i] for i in G)//3
    total=[all_blocks-red_blocks,red_blocks]
    def degree(i,c):
        return i if c else through-i
    edges=list(itertools.combinations_with_replacement(G,2))
    triples=[t for t in itertools.combinations_with_replacement(G,3)
             if all(t.count(v)<=N[v] for v in set(t))]
    cols=[(c,t) for c in (0,1) for t in triples]
    pairs=[Counter(itertools.combinations(t,2)) for c,t in cols]
    eq=[[p[e] for p in pairs] for e in edges]
    target=[N[i]*N[j] if i!=j else math.comb(N[i],2) for i,j in edges]
    for i in G:
        eq.append([c*t.count(i) for c,t in cols])
        target.append(N[i]*i)
    upper,cap=[],[]
    # Sum of same-color block degrees over the matching-color neighbors.
    F={(i,c):np.array([int(c==k)*sum(degree(v,c) for p,u in enumerate(t) if u==i
                                      for q,v in enumerate(t) if p!=q)
                       for k,t in cols]) for i in G for c in (0,1)}
    for size in range(1,len(G)):
        for group in itertools.combinations(G,size):
            inside=set(group)
            n=sum(N[i] for i in inside)
            # Turan's complete balanced six-partite graph.
            q,r=divmod(n,6)
            cut=math.comb(n,2)-r*math.comb(q+1,2)-(6-r)*math.comb(q,2)
            for color in (0,1):
                if n>=7:
                    upper.append([math.comb(sum(i in inside for i in t),2) if c==color else 0
                                  for c,t in cols])
                    cap.append(cut)
                if n>=3:
                    upper.append([int(c==color and all(i in inside for i in t)) for c,t in cols])
                    cap.append(n*n//9)
    extra=2*len(G)
    eq=[[*r,*([0]*extra)] for r in eq]
    upper=[[*r,*([0]*extra)] for r in upper]
    def row(block_terms,spoke_terms):
        return [*block_terms,*(spoke_terms.get((i,c),0) for i in G for c in (0,1))]
    for i in G:
        eq.append(row(F[i,0]+F[i,1],{(i,0):1,(i,1):1}))
        target.append(N[i]*(order-1+4*i*(through-i)))
        for c in (0,1):
            g=degree(i,1-c)
            base=N[i]*2*total[c]
            minimum=(2*g*(g-1)+(g if g%2==0 else 0)+2)//3
            upper.append(row(F[i,c],{}))
            cap.append(base-N[i]*minimum)
            # S=base-F is the sum of 2H+u for this group of centers.
            for mult,factor,bound in [(1,1,base),(3,1,3*base-2*N[i]*g*(g-1)),
                                      (-1,-1,-base+2*N[i]*(4*g*g//9))]:
                upper.append(row(mult*F[i,c],{(i,c):factor}))
                cap.append(bound)
            if g%2==0:
                upper.append(row(3*F[i,c],{(i,c):-1}))
                cap.append(3*base-2*N[i]*g*g)
    upper.append(row([0]*len(cols),{(i,c):2-degree(i,1-c) for i in G for c in (0,1)}))
    cap.append(-total[0]*total[1]+sum(N[i]*i*(through-i) for i in G))
    mass=all_blocks+order*(order-1)-2*sum(N[i]*(2*i-through)**2 for i in G)
    E=np.asarray(eq); U=np.asarray(upper); b=np.asarray(target); d=np.asarray(cap)
    if extend is not None:
        model=extend(N,G,cols,E,U,b,d)
        if model is None:
            return False
        E,U,b,d,extra_mass=model
        mass+=extra_mass
    nvar=E.shape[1]
    if inspect_model is not None:return inspect_model(E,U,b,d)
    lp=linprog(np.zeros(nvar),A_eq=E,b_eq=b,A_ub=U,b_ub=d,method="highs")
    if extend is not None and not lp.success and lp.status!=2:
        lp=linprog(np.zeros(nvar),A_eq=E,b_eq=b,A_ub=U,b_ub=d,method="highs-ipm",
                   options={"presolve":False})
        if not lp.success and lp.status!=2:
            print("undecided; retaining",N,lp.message,flush=True)
            return True
    if lp.success:
        return True
    assert lp.status==2,lp.message
    # The physical mass is the block count plus all one-spoke incidences.
    if extend is None:
        transposed=np.c_[E.T,U.T]
    else:
        from scipy.sparse import hstack
        transposed=hstack([E.T,U.T],format="csr")
    dual=linprog(-np.r_[b,d],A_ub=transposed,b_ub=np.zeros(nvar),
                 bounds=[(-1,1)]*len(b)+[(-1,0)]*len(d),method="highs")
    assert dual.success
    weights=[round(1_000_000_000*float(v)) for v in dual.x]
    y,z=weights[:len(b)],weights[len(b):]
    assert max(z)<=0
    lhs=sum(v*int(w) for v,w in zip(y,b))+sum(v*int(w) for v,w in zip(z,d))
    if extend is None:
        rhs=max(sum(v*int(w) for v,w in zip(y,E[:,j]))+
                sum(v*int(w) for v,w in zip(z,U[:,j])) for j in range(nvar))
    else:
        # Conservative overflow check before exact signed-int64 multiplication.
        assert max(map(abs,weights))*max(abs(int(v)) for v in transposed.data)*len(weights)<2**63
        rhs=int(max(transposed @ np.asarray(weights,dtype=np.int64)))
    assert lhs>mass*max(0,rhs),(N,lhs,rhs,dual.fun)
    return False


if __name__=="__main__":
    checked=0
    signed=[]
    order=31 if "--31" in sys.argv else 33
    for N in profiles(order):
        checked+=1
        if test(N):
            signed.append(N)
    ds=sorted({abs(2*i-(order-1)//2) for N in signed for i in N})
    absolute={tuple(sum(v for i,v in N.items() if abs(2*i-(order-1)//2)==d) for d in ds)
              for N in signed}
    print("tested",checked,"signed survivors",len(signed),"absolute survivors",len(absolute),
          "absolute by maximum doubled deviation",Counter(max((i for i,k in zip(ds,key) if k),default=0)
                                       for key in absolute))
