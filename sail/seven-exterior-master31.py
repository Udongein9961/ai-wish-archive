"""Project the exterior rows and their two disjoint color matchings onto automorphism orbits."""
from collections import Counter,defaultdict
from itertools import combinations
import argparse
import gzip
import json
from pathlib import Path
import runpy
import numpy as np
from fractions import Fraction
from math import gcd,lcm
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

HERE=Path(__file__).resolve().parent
ex=runpy.run_path(str(HERE/"seven-exterior-rows31.py"))
pairlib=runpy.run_path(str(HERE/"seven-side-pair-lists31.py"))


def automorphisms(adj,allowed,fixed_pack):
    n=len(adj);order=list(range(n));perm=[-1]*n;seen=set()
    wanted={tuple(sorted(t)) for t in fixed_pack}
    def search(x):
        if x==n:
            if {tuple(sorted(perm[v] for v in t)) for t in wanted}==wanted:yield tuple(perm)
            return
        for y in range(n):
            if y in seen or (allowed[x],allowed[x+1])!=(allowed[y],allowed[y^1]):continue
            if any((adj[x]>>u&1)!=(adj[y]>>perm[u]&1) or
                   (adj[x+1]>>u&1)!=(adj[y^1]>>perm[u]&1) for u in range(x)):continue
            seen.update((y,y^1));perm[x:x+2]=[y,y^1]
            yield from search(x+2)
            seen.difference_update((y,y^1))
    return list(search(0))


def match_counts(edges,orb,required=0,exact=None,accept=None):
    results=set()
    def dfs(i,used,word,selected):
        if exact is None or len(word)==exact:
            if required&~used==0 and (accept is None or accept(selected)):results.add(tuple(sorted(word)))
        if len(word)==exact:return
        for j in range(i,len(edges)):
            x,y=edges[j];bits=(1<<x)|(1<<y)
            if not used&bits:dfs(j+1,used|bits,word+(orb[x,y],),selected+((x,y),))
    dfs(0,0,(),())
    return results


def mate_partition(adj,mask,limit):
    tasks=[(x,y) for x,y in combinations(ex["vertices"](mask),2) if (x^1)!=y and adj[x]>>y&1]
    bits={e:1<<j for j,e in enumerate(tasks)}
    conflict={e:sum(bits[f] for f in tasks if e!=f and (not set(e).isdisjoint(f) or
                 any(adj[x]&sum(1<<y for y in f)==sum(1<<y for y in f) for x in e) or
                 any(adj[x]&sum(1<<y for y in e)==sum(1<<y for y in e) for x in f))) for e in tasks}
    def valid(chosen):
        pending=[e for e in tasks if e not in chosen];classes=[0]*limit
        def place(todo):
            if not todo:return True
            e=max(todo,key=lambda e:(sum(bool(conflict[e]&a) for a in classes),conflict[e].bit_count()))
            rest=[f for f in todo if e!=f]
            for k,a in enumerate(classes):
                if conflict[e]&a:continue
                classes[k]|=bits[e]
                if place(rest):return True
                classes[k]=a
                if a==0:break
            return False
        return place(pending)
    return valid


def model(adj,allowed,degree_rows,pack=(),fixed=False,certificate=None,replay=False,advanced=False,joint=False,diamonds=False,edge_shapes=None,matrix=False,explain=False,dual_first=False,exterior_ids=False,order=31,allowed_packs=None,clique_cuts=False,mate_transport=False,landmarks=(),small_set_cuts=True):
    n=len(adj);U=(1<<n)-1;pairs=list(combinations(range(n),2))
    assert n in (14,16)
    assert order in (31,33) and (order==31 or not (joint or diamonds or edge_shapes))
    outside=order-1-n;through=(order-1)//2;codegree_cap=7 if order==31 else 8
    variable_cap=order*(order-1)//2
    autos=automorphisms(adj,allowed,pack)
    if landmarks:
        assert mate_transport
        autos=[g for g in autos if all(g[x]==x for x in landmarks)]
    if allowed_packs is not None:
        family=sorted(set(tuple(sorted(tuples)) for tuples in allowed_packs))
        assert family and all(len(triples)==len(family[0]) for triples in family)
        permitted_family=set(family)
        def image(triples,p):
            return tuple(sorted(tuple(sorted(p[v] for v in t)) for t in triples))
        autos=[p for p in autos if all(image(triples,p) in permitted_family for triples in family)]
        pack_bits=defaultdict(int);edge_bits=defaultdict(int)
        for j,triples in enumerate(family):
            for t in triples:
                pack_bits[t]|=1<<j
                for e in combinations(t,2):edge_bits[e]|=1<<j
        all_bits=(1<<len(family))-1
    def orbit(points):
        return min(tuple(sorted(p[x] for x in points)) for p in autos)
    vo={x:orbit((x,))[0] for x in range(n)};eo={e:orbit(e) for e in pairs}
    vertices=Counter(vo.values());edges=Counter(eo.values())
    indexed={};bounds=[];row=[];col=[];val=[];k=0
    def bound(key,lo,hi):
        assert key not in indexed
        indexed[key]=len(bounds);bounds.append((lo,hi))
    def add(terms):
        nonlocal k
        for key,v in terms.items():
            if v:row.append(indexed[key]);col.append(k);val.append(v)
        k+=1
    def inc(t,key,v=1):t[key]=t.get(key,0)+v
    bound("selector",1,1);bound("H",0,0)
    for i in range(5,11):
        bound(("A",i),0,0);bound(("D",i),0,0)
    for x,num in vertices.items():
        bound(("class",x),num,num);bound(("deg",x),0,0)
    own=pairlib["external_bounds"](adj,order=order);opp=pairlib["external_bounds"](adj,True,order=order)
    pair_min={}
    for x,y in pairs:
        c=(adj[x]>>y)&1
        inside_opp=sum(int(((adj[x]>>z)&1)==((adj[y]>>z)&1)==1-c) for z in range(n) if z not in (x,y))+(1-c)
        pair_min[x,y]=codegree_cap-own[x,y][1]+own[x,y][0],inside_opp+opp[x,y][0]
    for e,num in edges.items():
        bound(("own",e),num*own[e][0],num*own[e][1]);bound(("opp",e),num*opp[e][0],None)
        if e[0]^1!=e[1]:bound(("cover",e),num,num)
    blocks=[t for t in combinations(range(n),3) if all(not(adj[x]>>y&1) for x,y in combinations(t,2))
            and (adj[t[0]]|adj[t[1]]|adj[t[2]])==U-sum(1<<v for v in t)]
    if allowed_packs is not None:
        blocks=[t for t in blocks if t in pack_bits]
        assert set(blocks)==set(pack_bits)
    borbits=Counter(orbit(t) for t in (pack if fixed else blocks))
    for t,num in borbits.items():
        bound(("blocks",t),num if fixed else 0,num)
        terms={"H":1,("blocks",t):1}
        if allowed_packs is not None:
            bound(("fromPack",t),0,0);terms["fromPack",t]=-1
        if advanced:
            bound(("hit",t),None,outside*num);terms["hit",t]=outside
            if t in {orbit(s) for s in pack}:bounds[indexed["blocks",t]]=(num,num)
        for e in combinations(t,2):inc(terms,("cover",eo[e]))
        add(terms)
    if allowed_packs is not None:
        bound("packChoice",1,1)
        groups=defaultdict(int)
        for j,triples in enumerate(family):
            representative=min(image(triples,p) for p in autos)
            groups[representative]|=1<<j
        for j,(triples,bitset) in enumerate(groups.items()):
            terms={"packChoice":1}
            for t in triples:inc(terms,("fromPack",orbit(t)))
            if len(groups)<=64:
                bound(("packRows",j),None,outside*bitset.bit_count());terms["packRows",j]=outside
            add(terms)
    selectors={}
    for pop,A,H in degree_rows:
        if fixed and H!=len(pack):continue
        terms={"selector":1,"H":-H}
        for i in range(6):
            terms["A",5+i]=-A[i];terms["D",5+i]=-(pop[i]-A[i]-(5+i==n//2))
        selectors[k]=(tuple(pop),tuple(A),H);add(terms)
    labelcuts={}
    for x in vertices:
        labelcuts[x]=[s for s in range(1,allowed[x]) if s&~allowed[x]==0] if joint else []
        for s in labelcuts[x]:
            for c in (0,1):bound(("typecut",x,s,c),None,0)
        for d in range(5,11):
            if allowed[x]>>(d-5)&1:
                nr=2*d-1-adj[x].bit_count()
                terms={("class",x):1,("A",d):1,("deg",x):-nr}
                for s in labelcuts[x]:
                    if s>>(d-5)&1:terms["typecut",x,s,1]=-nr;terms["typecut",x,s,0]=-(outside-nr)
                add(terms)
    if clique_cuts:
        clique_lib=runpy.run_path(str(HERE/"exterior-clique-rows.py"))
        clique_rows=clique_lib["constraints"](adj,orbit,bound)
    if mate_transport:
        landmark_model=None
        if landmarks:
            landmark_model=runpy.run_path(str(HERE/"exterior-landmark-pairs.py"))["LandmarkPairs"](
                adj,allowed,outside,landmarks,bound,add)
        transport=runpy.run_path(str(HERE/"exterior-mate-transport.py"))["MateTransport"](adj,autos,vo,bound,landmark_model)
    patterns=ex["possibilities"](adj,allowed,order=order,small_set_cuts=small_set_cuts);canonical={};kept=0
    pair_bounds=runpy.run_path(str(HERE/"seven-exterior-pairbounds31.py")) if joint else None
    diamond=runpy.run_path(str(HERE/"seven-exterior-diamonds31.py")) if diamonds else None
    shapes=diamond["catalog"](adj) if diamond else ()
    shape_lib=runpy.run_path(str(HERE/"seven-edge-subgraphs31.py")) if edge_shapes else None
    signatures={}
    if edge_shapes:
        assert joint
        with gzip.open(edge_shapes,"rt",encoding="ascii") as stream:shape_data=json.load(stream)
    local={};exterior_columns={}
    exterior_degrees={5+i for pop,A,_ in degree_rows for i in range(6) if pop[i]>A[i]+(5+i==n//2)}
    for mask,d,rm,bm,R,B in patterns:
        if (n==16 or order==33) and d not in exterior_degrees:continue
        if mask not in canonical:
            images={sum(1<<g[v] for v in ex["vertices"](mask)) for g in autos}
            rep=min(images)
            for other in images:canonical[other]=rep
        if mask!=canonical[mask]:continue
        if any(not any(mask>>x&1 for x in t) for t in pack):continue
        blue_accept=None
        if allowed_packs is not None:
            live=all_bits
            for t,used in pack_bits.items():
                if not any(mask>>v&1 for v in t):live&=~used
            if not live:continue
            def blue_accept(chosen):
                choices=live
                for e in chosen:choices&=~edge_bits[e]
                return choices!=0
        ds=allowed
        if joint:
            if mask not in local:local[mask]=pair_bounds["bounds"](adj,mask)
            ds=pair_bounds["allowed_types"](adj,allowed,mask,d,local[mask])
            if not all(ds):continue
        if diamond:
            ds=diamond["restrict"](shapes,mask,d,ds)
            if not all(ds):continue
        if shape_lib:
            if mask not in signatures:signatures[mask]=shape_lib["available"](adj,mask,shape_data)
            ds=shape_lib["degree_domains"](signatures[mask],ds,mask,d,pair_min,local[mask])
            if not all(ds):continue
        needed=sum(1<<x for x in ex["vertices"](mask) if
                   max(i+5 for i in range(6) if ds[x]>>i&1)==adj[x].bit_count())
        if pack:
            occupied={e for t in pack for e in combinations(t,2)}
            B=[e for e in B if e not in occupied]
        w=outside-1-2*d+mask.bit_count()
        accept=mate_partition(adj,mask,w) if advanced else None
        match_labels=eo
        if mate_transport:
            endpoint=transport.endpoints(mask)
            match_labels={(x,y):(eo[x,y],tuple(sorted(endpoint[x]+endpoint[y]))) for x,y in R+B}
        red=match_counts(R,match_labels,needed,accept=accept);blue=match_counts(B,match_labels,exact=through-d-w,accept=blue_accept)
        if not red or not blue:continue
        terms={("D",d):1}
        if clique_cuts:clique_lib["column"](clique_rows,mask,terms)
        if mate_transport:
            if landmarks:landmark_model.exterior(terms,mask,d)
            for entries in endpoint:
                for key,amount in entries:inc(terms,key,amount)
        if allowed_packs is not None and len(groups)<=64:
            for j,bits in enumerate(groups.values()):inc(terms,("packRows",j),(bits&~live).bit_count())
        if joint:
            for x,types in enumerate(ds):
                for s in labelcuts[vo[x]]:
                    if types&~s==0:inc(terms,("typecut",vo[x],s,(mask>>x)&1))
        if advanced:
            for t in (pack if fixed else blocks):
                if not any(mask>>x&1 for x in t):inc(terms,("hit",orbit(t)))
        for x in ex["vertices"](mask):inc(terms,("deg",vo[x]))
        for x,y in pairs:
            if (mask>>x^mask>>y)&1:continue
            which="own" if (mask>>x&1)==(adj[x]>>y&1) else "opp"
            inc(terms,(which,eo[x,y]))
        for c,choices in enumerate((red,blue)):
            balance=("match",kept,c);bound(balance,0,0);terms[balance]=-1
            for word in choices:
                mt={balance:1}
                for label in word:
                    if mate_transport:
                        e,entries=label
                        for key,amount in entries:inc(mt,key,-amount)
                    else:e=label
                    inc(mt,("cover",e))
                add(mt)
        if exterior_ids:exterior_columns[k]=(mask,d)
        add(terms);kept+=1
    if mate_transport:transport.add_pairs(add)
    a=coo_matrix((val,(row,col)),shape=(len(bounds),k)).tocsr()
    if exterior_ids:
        assert matrix
        return a,bounds,selectors,exterior_columns,autos
    if matrix:return a,bounds,selectors
    eq=[i for i,(lo,hi) in enumerate(bounds) if lo==hi]
    lo=[i for i,(l,h) in enumerate(bounds) if l!=h and l is not None]
    hi=[i for i,(l,h) in enumerate(bounds) if l!=h and h is not None]
    from scipy.sparse import vstack
    ae=a[eq];be=np.array([bounds[i][0] for i in eq])
    au=vstack([a[hi],-a[lo]]).tocsr();bu=np.array([bounds[i][1] for i in hi]+[-bounds[i][0] for i in lo])
    print("group, row orbits, matrix",len(autos),kept,a.shape,a.nnz,flush=True)
    def check(w,cap=None):
        verify=Counter();cost=0
        for i,m in w:
            l,h=bounds[i];assert m and (m>0 and h is not None or m<0 and l is not None)
            cost+=m*(h if m>0 else l)
            rr=a.getrow(i)
            for j,v in zip(rr.indices,rr.data):verify[int(j)]+=m*int(v)
        if cap is not None:
            # Each column counts root choices, points, internal triples,
            # or one chosen matching per exterior point. Each count is at
            # most the number of unordered pairs in the entire STS.
            assert cap==variable_cap
            cost+=cap*sum(-v for v in verify.values() if v<0)
        assert cost<0 and (cap is not None or all(v>=0 for v in verify.values())),(cost,min(verify.values(),default=0))
        return cost
    if replay:
        data=json.loads(certificate.read_text())
        if isinstance(data,dict) and "opposedBounds" in data:
            j=data["opposedBounds"];assert type(j) is int and 0<=j<len(bounds)
            l,h=bounds[j];assert l is not None and h is not None and l>h
            result=dict(replayed=2,rhs=h-l)
            if explain:result["opposedBounds"]=[next(k for k,v in indexed.items() if v==j),l,h]
            return result
        w,cap=(data["weights"],data["cap"]) if isinstance(data,dict) else (data,None)
        result=dict(replayed=len(w),rhs=check(w,cap))
        if explain:
            names={v:k for k,v in indexed.items()}
            result["terms"]=[(names[j],weight,bounds[j]) for j,weight in w]
        return result
    if certificate:
        for i,(l,h) in enumerate(bounds):
            if l is not None and h is not None and l>h:
                certificate.write_text(json.dumps({"opposedBounds":i})+"\n")
                return dict(group=len(autos),patterns=kept,shape=a.shape,status=2,message="incompatible pair bounds")
        for i in np.flatnonzero(a.getnnz(axis=1)==0):
            l,h=bounds[i]
            if l is not None and l>0 or h is not None and h<0:
                w=[[int(i),-1 if l is not None and l>0 else 1]]
                check(w);certificate.write_text(json.dumps(w)+"\n")
                return dict(group=len(autos),patterns=kept,shape=a.shape,status=2,message="empty incidence row")
    sol=None if dual_first else linprog(np.zeros(k),A_eq=ae,b_eq=be,A_ub=au,b_ub=bu,method="highs",
                options={"threads":1,"time_limit":180})
    if certificate and (dual_first or sol.status in (2,4)):
        order=hi+lo+eq+eq
        signs=[1]*len(hi)+[-1]*len(lo)+[1]*len(eq)+[-1]*len(eq)
        coeff=vstack((au,ae,-ae)).tocsr()
        costs=np.r_[bu,be,-be]
        dual=linprog(np.ones(len(order)),A_ub=vstack((-coeff.T,coo_matrix(costs.reshape(1,-1)))),
            b_ub=np.r_[np.zeros(k),-1],method="highs",options={"threads":1,"time_limit":300})
        if not dual.success:
            return dict(group=len(autos),patterns=kept,shape=a.shape,status=4,message=dual.message)
        for den in (100,1000,10000,100000,1000000,10000000):
            vals=defaultdict(Fraction)
            for i,s,v in zip(order,signs,dual.x):
                if v>1e-10:vals[i]+=s*Fraction(float(v)).limit_denominator(den)
            scale=lcm(*(v.denominator for v in vals.values()))
            w=[[i,int(v*scale)] for i,v in sorted(vals.items()) if v]
            try:check(w)
            except AssertionError:continue
            certificate.write_text(json.dumps(w,separators=(",",":"))+"\n")
            print("exact integer separation",len(w),check(w),flush=True);break
        else:
            for scale in (10**8,10**10,10**12,10**14):
                vals=Counter()
                for i,s,v in zip(order,signs,dual.x):vals[i]+=s*round(scale*v)
                w=[[i,int(v)] for i,v in sorted(vals.items()) if v]
                try:cost=check(w,variable_cap)
                except AssertionError:continue
                certificate.write_text(json.dumps(dict(weights=w,cap=variable_cap),separators=(",",":"))+"\n")
                print("bounded integer separation",len(w),cost,flush=True);break
            else:raise ValueError("could not reconstruct a valid separating inequality")
        return dict(group=len(autos),patterns=kept,shape=a.shape,status=2,message="verified integer separator")
    assert sol is not None
    return dict(group=len(autos),patterns=kept,shape=a.shape,status=sol.status,message=sol.message)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("input",type=Path)
    p.add_argument("out",type=Path);p.add_argument("--indices",type=int,nargs="+",required=True)
    p.add_argument("--archive",type=Path);p.add_argument("--replay",action="store_true")
    p.add_argument("--advanced",action="store_true")
    p.add_argument("--joint",action="store_true")
    p.add_argument("--diamonds",action="store_true")
    p.add_argument("--edge-shapes",type=Path)
    p.add_argument("--clique-cuts",action="store_true")
    p.add_argument("--mate-transport",action="store_true")
    p.add_argument("--dual-first",action="store_true")
    p.add_argument("--landmarks",type=int,nargs="+",default=())
    z=p.parse_args();data=json.loads(z.input.read_text());results={}
    for i in z.indices:
        _,_,adj,allowed,ids=data["graphs"][i]
        cert=z.archive/f"g{i}.json" if z.archive else None
        if cert:cert.parent.mkdir(parents=True,exist_ok=True)
        results[i]=model(adj,allowed,[data["rows"][j] for j in ids],certificate=cert,replay=z.replay,
                         advanced=z.advanced,joint=z.joint,diamonds=z.diamonds,edge_shapes=z.edge_shapes,
                         clique_cuts=z.clique_cuts,mate_transport=z.mate_transport,dual_first=z.dual_first,landmarks=z.landmarks)
        print(i,results[i],flush=True);z.out.write_text(json.dumps(results)+"\n")
