"""Exact neighborhood degree, induced-edge and opposite-block counts in a rooted CNF."""
from functools import lru_cache
from itertools import combinations
from math import comb
from pathlib import Path
import json
import runpy

HERE=Path(__file__).resolve().parent
types=runpy.run_path(str(HERE/"neighbor-types.py"))


@lru_cache(None)
def local_table(population,a,maximum_w,high_profit):
    N=dict(population);G=tuple(N);n=sum(N.values());t=(n-1)//2;g=t-a
    red=sum(d*N[d] for d in G)//3;blue=n*(n-1)//6-red
    ns=tuple(N[d]-(d==a) for d in G)
    packed=types["packing_test"]((),high_sample_profit=[(10,8)]) if high_profit else None
    out=[]
    for R in types["compositions"](ns,2*a):
        B=tuple(x-y for x,y in zip(ns,R))
        Fr=sum(d*r for d,r in zip(G,R));Fb=sum((t-d)*b for d,b in zip(G,B))
        Sr,Sb=2*red-Fr,2*blue-Fb
        total=n-1+4*a*g-Fr-Fb
        lr,hr=types["allowed_u"](Sr,g,red,a,G,B)
        lb,hb=types["allowed_u"](Sb,a,blue,g,[t-d for d in G],R)
        if (Sr+Sb-total)%2:continue
        for ur in range(max(lr,total-hb),min(hr,total-lb)+1,2):
            ub=total-ur
            # Side c contains exactly 2*d_c same-color neighbors. H counts
            # entirely contained blocks of color 1-c, e counts its c-pairs.
            H=((Sr-ur)//2,(Sb-ub)//2)
            e=(comb(2*g,2)-Sr-H[0],comb(2*a,2)-Sb-H[1])
            if not all(comp and sum(comp)==2*d and 2*d<=2*E<=sum(z*min(d,h,maximum_w) for z,h in zip(comp,other))
                       for d,E,comp,other in ((a,e[1],R,G),(g,e[0],B,[t-i for i in G]))):continue
            if packed and any(not packed(d,d*d-E,h) for d,E,h in zip((g,a),e,H)):continue
            out.append((R,e,H))
    return out


def profile_cuts(N,roots,maximum_w,high_profit=False,both=False,all_degree_types=False,root_hall=False,binary_large=False,triangle_bounds=False,tip_support=False,moving_roots=()):
    """Attach to solve(...,profiles=[the single signed N],profile_callback=...)."""
    population=tuple(sorted((d,m) for d,m in N.items() if m));roots=tuple(roots)
    def impose(state,bounds,fixed_roots,assignments,edges,triples,pool,formula,thresholds,force_count):
        G=tuple(d for d,_ in population);n=state.n;t=(n-1)//2
        assert n==sum(dict(population).values())
        if root_hall:
            runpy.run_path(str(HERE/"diamond-signature-hall.py"))["signature_hall"](state,roots,edges,triples,pool,formula)
        if triangle_bounds:
            runpy.run_path(str(HERE/"diamond-neighbor-triangles.py"))["add_triangle_bounds"](state,bounds,roots,edges,pool,formula)
        if tip_support:
            runpy.run_path(str(HERE/"diamond-tip-support.py"))["row_support"](state,bounds,roots,edges,triples,pool,formula,maximum=maximum_w)
        binary=runpy.run_path(str(HERE/"core-extension-sat.py"))["weighted_bits"] if binary_large else None
        def counter(values,known):
            if binary and len(values)>48:
                return known,len(values),binary([(v,1) for v in values],pool,formula),None
            return known,len(values),thresholds(values),thresholds([-v for v in values])
        def select_vectors(vectors,counters,guard=None):
            selectors={};ls=[]
            for vector in sorted(set(vectors)):
                if any(not known<=x<=known+length for x,(known,length,_,_) in zip(vector,counters)):continue
                sel=pool.id();ls.append(sel)
                for j,(x,(known,_,yes,no)) in enumerate(zip(vector,counters)):
                    if (j,x) not in selectors:
                        atom=pool.id();selectors[j,x]=atom
                        if no is not None:force_count(atom,x-known,yes,no)
                        else:
                            for bit,v in enumerate(yes):
                                wanted=(x-known)>>bit&1
                                if v is not None:formula.append([-atom,v if wanted else -v])
                                elif wanted:formula.append([-atom])
                    formula.append([-sel,selectors[j,x]])
            formula.append(([-guard] if guard is not None else [])+ls)
        if all_degree_types:
            # Sum R=2a determines the most populous class from all the others.
            tracked=[j for j,d in enumerate(G) if d!=max(G,key=lambda v:N[v])]
            for i in range(n):
                if i in roots:continue
                dy=[]
                for j in tracked:
                    d=G[j];values=[];known=0
                    for x in range(n):
                        if x==i or state.g[0][i]>>x&1:continue
                        edge=edges[i][x];red=bool(state.g[1][i]>>x&1)
                        if x<fixed_roots:
                            if bounds[x]!=(d,d):continue
                            if red:known+=1
                            else:values.append(edge)
                        elif (x,d) in assignments:
                            lit=assignments[x,d]
                            if red:values.append(lit)
                            else:
                                bothlit=pool.id()
                                formula.extend(([-bothlit,edge],[-bothlit,lit],[bothlit,-edge,-lit]))
                                values.append(bothlit)
                    dy.append(counter(values,known))
                for a in G:
                    if i<fixed_roots and bounds[i]!=(a,a) or i>=fixed_roots and (i,a) not in assignments:continue
                    rows=(tuple(R[j] for j in tracked) for R,_,_ in local_table(population,a,maximum_w,high_profit))
                    select_vectors(rows,dy,assignments.get((i,a)))
        for i in moving_roots:
            a,hi=bounds[i];assert a==hi and i not in roots
            dy=[]
            for d in G:
                values=[];known=0
                for x in range(n):
                    if x==i or state.g[0][i]>>x&1:continue
                    red=bool(state.g[1][i]>>x&1)
                    if x<fixed_roots:
                        if bounds[x]!=(d,d):continue
                        if red:known+=1
                        else:values.append(edges[x][i])
                    elif (x,d) in assignments:
                        lit=assignments[x,d]
                        if red:values.append(lit)
                        else:
                            atom=pool.id();e=edges[x][i]
                            formula.extend(([-atom,e],[-atom,lit],[atom,-e,-lit]));values.append(atom)
                dy.append(counter(values,known))
            c=int(a<=t-a)
            features=runpy.run_path(str(HERE/"diamond-moving-side.py"))["colored_subsets"](state,i,c,edges,triples,pool,formula)
            select_vectors((R+(e[c],H[c]) for R,e,H in local_table(population,a,maximum_w,high_profit)),dy+[counter(*term) for term in features])
        for i in roots:
            a,hi=bounds[i];assert a==hi and (state.g[0][i]|state.g[1][i]).bit_count()==n-1
            nbr=[[x for x in range(n) if state.g[c][i]>>x&1] for c in (0,1)]
            dy=[]
            for d in G:
                dy.append(counter([assignments[x,d] for x in nbr[1] if x>=fixed_roots and (x,d) in assignments],
                                  sum(x<fixed_roots and bounds[x]==(d,d) for x in nbr[1])))
            sides=(0,1) if both else (int(a<=t-a),)
            target=[]
            for c in sides:
                side=set(nbr[c]);known=0;values=[];sgn=1 if c else -1
                for x,y in combinations(sorted(side),2):
                    if state.g[c][x]>>y&1:known+=1
                    elif not state.g[1-c][x]>>y&1:values.append(sgn*edges[x][y])
                target.append(counter(values,known))
                blocks=[v for v,(tri,k) in triples.items() if k!=c and all(x in side for x in tri)]
                h=sum(k!=c and all(x in side for x in tri) for tri,k in state.blocks.items())
                target.append(counter(blocks,h))
            counters=dy+target
            choices=set()
            for R,e,H in local_table(population,a,maximum_w,high_profit):
                vector=R+tuple(x for c in sides for x in (e[c],H[c]))
                if all(known<=x<=known+length for x,(known,length,_,_) in zip(vector,counters)):choices.add(vector)
            # Share selectors enforcing one coordinate value, then combine them
            # by a disjunction over the complete feasible local rows.
            select_vectors(choices,counters)
    return impose


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--cnf-control",action="store_true");args=p.parse_args()
    blocks=json.loads((HERE/"nine-certificates/n27-r3-b0000-f0/blocks.json").read_text())
    for flip in (0,1):
        colors={tuple(sorted(p)):col^flip for tri,col in blocks for p in combinations(tri,2)}
        adj=lambda i,j:colors[tuple(sorted((i,j)))]
        degree=[sum(adj(i,j) for j in range(27) if i!=j)//2 for i in range(27)]
        G=sorted(set(degree));N=tuple((d,degree.count(d)) for d in G)
        for i,a in enumerate(degree):
            side=[{j for j in range(27) if i!=j and adj(i,j)==c} for c in (0,1)]
            R=tuple(sum(degree[j]==d for j in side[1]) for d in G)
            H=tuple(sum((k^flip)!=c and set(tri)<=side[c] for tri,k in blocks) for c in (0,1))
            e=tuple(sum(adj(x,y)==c for x,y in combinations(side[c],2)) for c in (0,1))
            assert (R,e,H) in local_table(N,a,13,False),(i,R,e,H)
        if args.cnf_control:
            model=runpy.run_path(str(HERE/"core-extension-sat.py"));state=model["lib"]["State"](27)
            for tri,c in blocks:state.block(tuple(tri),c^flip)
            hist=dict(N);profile=tuple(hist.get(d,0) for d in range(11))
            hook=profile_cuts(hist,(0,1,2),13,both=True,all_degree_types=True)
            f=model["solve"](state,[(d,d) for d in degree],"glucose4",0,profiles=[profile],profile_roots=3,
                             profile_callback=hook,compile_only=True)[0]
            with model["Solver"](name="glucose4",bootstrap_with=f) as s:assert s.solve()
    print("all 54 concrete rooted degree, edge and block count vectors checked")
