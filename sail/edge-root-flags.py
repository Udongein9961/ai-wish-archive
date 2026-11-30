"""Six-vertex frequencies conditional on the full own-color neighborhood of a pair."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations
import json
from math import comb
from pathlib import Path
import runpy

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, csr_matrix, diags, hstack, vstack

HERE = Path(__file__).resolve().parent
old = runpy.run_path(str(HERE / "profile-flags.py"))


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def word(adj, pts):
    return sum(((adj[v] >> u) & 1) << (i*(i-1)//2+j)
               for i, v in enumerate(pts) for j, u in enumerate(pts[:i]))


@lru_cache(None)
def canonical(k, graph, left, right):
    def code(p):
        g = sum(((graph >> (max(v,u)*(max(v,u)-1)//2+min(v,u))) & 1) << (i*(i-1)//2+j)
                for i,v in enumerate(p) for j,u in enumerate(p[:i]))
        masks = [sum(((m >> v) & 1) << i for i,v in enumerate(p)) for m in (left,right)]
        return (g, *masks)
    return min(code(p) for p in permutations(range(k)))


def key(k, graph, l, r, p, q, lp, rp, mate):
    return (k, mate, min((p,q,lp,rp,*canonical(k,graph,l,r)),
                         (q,p,rp,lp,*canonical(k,graph,r,l))))


def observed(adj, blocks, x, y, rest):
    mate = blocks.get(tuple(sorted((x,y))))
    ordinary = [v for v in rest if v != mate and adj[x] & adj[y] & (1 << v)]
    p = [v for v in rest if (adj[x] >> v & 1) and not (adj[y] >> v & 1)]
    q = [v for v in rest if (adj[y] >> v & 1) and not (adj[x] >> v & 1)]
    def marks(z, candidates):
        def completion(v):
            return blocks.get(tuple(sorted((z,v))))
        seen = sum(int(completion(v) in candidates) << i for i,v in enumerate(ordinary))
        paired = sum(completion(v) in candidates for v in candidates)
        assert paired % 2 == 0
        return seen, paired//2
    l, lp = marks(x,p); r,rp = marks(y,q)
    return key(len(ordinary), word(adj,ordinary), l,r,len(p),len(q),lp,rp,int(mate in rest))


@lru_cache(None)
def smaller_graphs(g,k):
    hist = Counter()
    for chosen in combinations(range(len(g)), k):
        graph = word(g,chosen)
        for l in range(1<<k):
            for r in range(1<<k):
                if k+l.bit_count()+r.bit_count() <= 4:
                    hist[canonical(k,graph,l,r)] += 1
    return hist


@lru_cache(None)
def paired_ways(singles, pairs, take, full):
    # Choose unrestricted singletons, both ends of full pairs, and at most
    # one end from every other pair.
    return choose(pairs,full)*sum(choose(singles,i)*choose(pairs-full,take-2*full-i)*2**(take-2*full-i)
                                  for i in range(take-2*full+1))


def expected(n,a,b,g):
    m=len(g);w=m+1; opposite=n-2*(a+b)+w
    assert a>=w and b>=w and opposite>=0
    hist=Counter()
    for k in range(min(4,m)+1):
        for (graph,l,r), copies in smaller_graphs(g,k).items():
            for mate in (0,1):
                rem=4-k-mate
                for p in range(l.bit_count(),rem+1):
                    for q in range(r.bit_count(),rem-p+1):
                        d=choose(opposite,rem-p-q)
                        if not d:continue
                        for lp in range((p-l.bit_count())//2+1):
                            f=paired_ways(m-k,a-w,p-l.bit_count(),lp)
                            for rp in range((q-r.bit_count())//2+1):
                                v=d*copies*f*paired_ways(m-k,b-w,q-r.bit_count(),rp)
                                if v:hist[key(k,graph,l,r,p,q,lp,rp,mate)]+=v
    assert sum(hist.values())==comb(n-2,4)
    return hist


def child_columns():
    catalog=old["lib"]["Catalog"](6)
    children=[]
    for g,m,_,_ in catalog.patterns():
        adj=[0]*6
        for j,(x,y) in enumerate(catalog.pairs):
            if g>>j&1:adj[x]|=1<<y;adj[y]|=1<<x
        bs={}
        for i,t in enumerate(catalog.triples):
            if m>>i&1:
                for h,z in enumerate(t):bs[tuple(sorted((t[h-1],t[h-2])))]=z
        bycolor=([63^(1<<x)^a for x,a in enumerate(adj)],adj)
        counts=Counter()
        for x,y in catalog.pairs:
            c=(adj[x]>>y)&1
            counts[c,observed(bycolor[c],bs,x,y,[v for v in range(6) if v not in (x,y)])]+=1
        children.append((counts,g not in (0,32767)))
    return children


max31=runpy.run_path(str(HERE/"diamond-maxedge31.py"))


@lru_cache(None)
def diagrams(n,a,b,w):
    if w>min(a,b) or n-2*(a+b)+w<0:return []
    if n==31:
        gs=max31["shapes"](a,b,w)
        if w==7 and a==7 and b<=8:
            seed31=json.loads((HERE/"maximum-seven-final-cover-seed.json").read_text())
            row=seed31[f"7/7,{b}"];assert len(gs)==row["total"]
            gs=[gs[j] for j in row["pending"]]
        return gs
    if w==8 and a==8 and b in (8,9):
        seed33=json.loads((HERE/"common-eight-star-filter3.json").read_text())
        graphs33=json.loads((HERE/"common-edge-graphs.json").read_text())
        return [graphs33[i][0] for i in seed33[f"{b},8"]["open"]]
    count=n-2*(a+b)+w
    near=max31["kit"]
    return [g for g in near["shapes"](w-1,False,count) if near["spect"]["matching_cover"](g,count)]


@lru_cache(None)
def edge_histograms(n,a,b):
    result=set()
    for w in range(1,(7 if n==31 else 8)+1):
        for g in diagrams(n,a,b,w):
            result.add(tuple(sorted(expected(n,a,b,tuple(g)).items())))
    return sorted(result)


def matrix(n,N,children,base):
    t=(n-1)//2; keys={};ri=[];ci=[];vs=[];targets={}
    def put(key,col,value):
        idx=keys.setdefault(key,len(keys))
        ri.append(idx);ci.append(col);vs.append(value)
    retained=[i for i,(_,ok) in enumerate(children) if ok]
    for col,i in enumerate(retained):
        put("mass",col,1)
        for label,val in children[i][0].items():put(label,col,val)
    targets["mass"]=comb(n,6)
    col=len(retained)
    for i,j in combinations_with_replacement(sorted(N),2):
        total=comb(N[i],2) if i==j else N[i]*N[j]
        if not total:continue
        targets["joint",i,j]=total
        for c in (0,1):
            a,b=sorted((i,j) if c else (t-i,t-j))
            for hist in edge_histograms(n,a,b):
                put(("joint",i,j),col,1)
                if c:
                    put(("red",i),col,1);put(("red",j),col,1)
                for label,v in hist:put((c,label),col,-v)
                col+=1
    for i in N:
        targets["red",i]=2*i*N[i]
    for key in targets:keys.setdefault(key,len(keys))
    M=coo_matrix((vs,(ri,ci)),shape=(len(keys),col),dtype=np.int64).tocsr()
    ext=hstack((base[:,retained],csr_matrix((base.shape[0],col-len(retained)),dtype=np.int64)))
    rhs=np.zeros(len(keys)+base.shape[0],dtype=np.int64)
    for k,v in targets.items():rhs[keys[k]]=v
    return vstack((M,ext)).tocsr(),rhs,len(retained)


def verify(A,rhs,child,n,weights):
    assert len({i for i,_ in weights})==len(weights)
    score=[0]*A.shape[1];bound=0
    for i,v in weights:
        assert type(i) is int and 0<=i<len(rhs) and type(v) is int
        bound+=v*int(rhs[i]);row=A.getrow(i)
        for col,k in zip(row.indices,row.data):score[col]+=v*int(k)
    lower=comb(n,6)*min(score[:child])+comb(n,2)*min(score[child:])
    assert lower>bound,(lower,bound)
    return lower-bound


def relaxation(A,rhs,child,n,seconds,certificate=None,replay=False):
    if replay:
        with certificate.open() as stream:weights=json.load(stream)
        return {"replayed":len(weights),"margin":verify(A,rhs,child,n,weights)}
    sizes=np.r_[np.full(child,comb(n,6)),np.full(A.shape[1]-child,comb(n,2))]
    M=A@diags(sizes)
    s=np.maximum(1,abs(M).max(axis=1).toarray().ravel())
    scaled=diags(1/s)@M
    res=linprog(np.zeros(A.shape[1]),A_eq=scaled,b_eq=rhs/s,
                method="highs",options={"threads":1,"time_limit":seconds})
    out={"status":int(res.status),"matrix":list(A.shape),"message":res.message}
    if res.status==2 and certificate:
        constraints=vstack((-scaled.T,csr_matrix((rhs/s).reshape(1,-1)))).tocsr()
        dual=linprog(np.ones(2*len(s)),A_ub=hstack((constraints,-constraints)),
                     b_ub=np.r_[np.zeros(A.shape[1]),-1],method="highs",
                     options={"threads":1,"time_limit":seconds})
        if dual.success:
            for scale in (10**12,10**16,10**20,10**24):
                raw=(dual.x[:len(s)]-dual.x[len(s):])/s
                weights=[[i,round(float(v)*scale)] for i,v in enumerate(raw) if round(float(v)*scale)]
                try:margin=verify(A,rhs,child,n,weights)
                except AssertionError:continue
                certificate.parent.mkdir(exist_ok=True,parents=True)
                certificate.write_text(json.dumps(weights,separators=(",",":"))+"\n")
                out.update(weights=len(weights),margin=margin);break
    return out


def control():
    records=json.loads((HERE/"nine-certificates/n27-r3-b0000-f0/blocks.json").read_text())
    adj=[[0]*27 for _ in range(2)];blocks={}
    for t,c in records:
        for i,v in enumerate(t):
            x,y=sorted((t[i-1],t[i-2]));blocks[x,y]=v
            adj[c][x]|=1<<y;adj[c][y]|=1<<x
    tested=0;classes=set()
    for x,y in combinations(range(27),2):
        c=(adj[1][x]>>y)&1;g=adj[c];a,b=(g[z].bit_count()//2 for z in (x,y))
        vs=[v for v in range(27) if g[x]&g[y]&(1<<v) and v!=blocks[x,y]]
        shape=tuple(sum(((g[v]>>u)&1)<<j for j,u in enumerate(vs)) for v in vs)
        typ=(c,a,b,max31["kit"]["spect"]["canonical"](shape))
        if typ in classes:continue
        classes.add(typ)
        actual=Counter(observed(g,blocks,x,y,other)
                       for other in combinations([v for v in range(27) if v not in (x,y)],4))
        assert actual==expected(27,a,b,shape),(x,y,typ,actual-expected(27,a,b,shape))
        tested+=sum(actual.values())
    print("STS(27) pair classes",len(classes),"four-point extensions",tested,flush=True)


def quadratic_data(A,rhs,n,child):
    catalog=old["lib"]["Catalog"](6);moment=old["lib"]["FlagMoments"](catalog)
    j=0
    for g,m,_,_ in catalog.patterns():
        if g in (0,32767):continue
        moment.record(g,m,j,n-4);j+=1
    assert j==child
    mats=[(d,hstack((mat,csr_matrix((d*d,A.shape[1]-child),dtype=np.int64))).tocsr())
          for d,mat in moment.matrices(child)]
    # Scale raw counts into two probability vectors, each of mass one.
    sizes=np.r_[np.full(child,comb(n,6)),np.full(A.shape[1]-child,comb(n,2))]
    assert int(abs(A).max())*int(max(sizes))<2**63
    M=A.multiply(sizes).tocsr()
    # Remove exact common divisors to keep certificate multipliers short.
    for i in range(M.shape[0]):
        row=M.data[M.indptr[i]:M.indptr[i+1]]
        g=int(np.gcd.reduce(row,initial=abs(int(rhs[i]))))
        if g>1:row//=g;rhs[i]//=g
    return M,rhs,mats


def quadratic_test(A,rhs,n,child,iterations,certificate,replay,upper=None):
    M,rhs,mats=quadratic_data(A,rhs,n,child)
    if certificate:certificate.parent.mkdir(exist_ok=True,parents=True)
    if replay:
        proof=json.loads(certificate.read_text())
        _,target=old["lib"]["integer_separation"](M,rhs,mats,proof,upper,2)
        return {"verifiedQuadraticSeparation":int(target)}
    old["lib"]["semidefinite"](M,rhs,mats,iterations,certificate,0,[n-4]*len(mats),upper,2)
    return {"iterationsRequested":iterations,"certificate":bool(certificate and certificate.is_file())}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("profiles",type=Path);p.add_argument("out",type=Path)
    p.add_argument("--indices",type=int,nargs="+",default=[]);p.add_argument("--seconds",type=int,default=180)
    p.add_argument("--control",action="store_true");p.add_argument("--archive",type=Path);p.add_argument("--replay",action="store_true")
    p.add_argument("--gram-iterations",type=int,default=0)
    p.add_argument("--five-root-hulls",action="store_true")
    z=p.parse_args()
    if z.control:control();raise SystemExit
    assert z.indices and (not z.replay or z.archive)
    source=json.loads(z.profiles.read_text());n=source["order"]
    children=child_columns();data,m=old["build"](n);assert m==len(children)
    results={}
    for i in z.indices:
        N={int(j):v for j,v in source["signedProfiles"][i].items()}
        A,r,child=matrix(n,N,children,old["model"](n,N,data,m))
        dest=z.archive/f"p{i}.json" if z.archive else None
        if z.gram_iterations:
            upper=None
            if z.five_root_hulls:
                upper=runpy.run_path(str(HERE/"edge-root-upper.py"))["build"](
                    n,N,old["lib"],diagrams,word,paired_ways,child,A.shape[1])
            results[i]=quadratic_test(A,r,n,child,z.gram_iterations,dest,z.replay,upper)
        else:results[i]=relaxation(A,r,child,n,z.seconds,dest,z.replay)
        print(i,N,results[i],flush=True);z.out.write_text(json.dumps(results)+"\n")
