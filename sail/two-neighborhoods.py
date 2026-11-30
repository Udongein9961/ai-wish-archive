"""Cover arbitrary hosts by switching classes on both color neighborhoods of a center."""
from array import array
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import argparse,json,runpy

HERE=Path(__file__).parent
host=runpy.run_path(str(HERE/"core-extension-sat.py"))
lib=host["lib"]


@lru_cache(None)
def signed_pairs(size):
    return {p:1<<i for i,p in enumerate(combinations(range(1,size),2))}


def transform(mask,p):
    free=signed_pairs(len(p))
    def bit(i,j):
        return bool(mask&free.get(tuple(sorted((p[i],p[j]))),0))
    return sum(val for (i,j),val in free.items() if bit(i,j)^bit(0,i)^bit(0,j))


@lru_cache(None)
def orbits(size):
    width=len(signed_pairs(size));parts=(width+6)//7;tables=[]
    for k in range(size-1):
        p=list(range(size));p[k],p[k+1]=p[k+1],p[k]
        tables.append([tuple(transform(x<<(7*j),p) for x in range(128)) for j in range(parts)])
    seen=bytearray(1<<width);result=[]
    for m in range(1<<width):
        if seen[m]:continue
        seen[m]=1;q=array('I',[m])
        for x in q:
            a,b,c=x&127,(x>>7)&127,x>>14
            for tab in tables:
                y=tab[0][a]^(tab[1][b] if parts>1 else 0)^(tab[2][c] if parts>2 else 0)
                if not seen[y]:
                    seen[y]=1;q.append(y)
        result.append((m,len(q)))
    assert sum(s for m,s in result)==1<<width
    return result


def seed(a,b,first,second):
    state=lib["State"](1+2*(a+b));offset=1
    for size,mask,c in ((a,first,1),(b,second,0)):
        for i in range(size):
            state.block((0,offset+2*i,offset+2*i+1),c)
        for i,j in combinations(range(size),2):
            crossed=int(bool(mask&signed_pairs(size).get((i,j),0)))
            for k in (0,1):
                state.paint(offset+2*i+k,offset+2*j+(k^crossed^1),1-c)
        offset+=2*size
    return state


def symmetry(a,b):
    for offset,size in ((1,a),(1+2*a,b)):
        p=list(range(1+2*(a+b)))
        for i in range(size):
            x=offset+2*i;p[x],p[x+1]=x+1,x
        yield p


def control():
    data=json.loads((HERE/"nine-certificates/n27-r3-b0000-f0/blocks.json").read_text())
    colors={e:c for t,c in data for e in combinations(sorted(t),2)}
    for root in range(27):
        masks=[];order=[root];sizes=[]
        for c in (1,0):
            pairs=[sorted(v for v in t if v!=root) for t,k in data if root in t and k==c]
            size=len(pairs);sizes.append(size)
            signs={}
            for i,j in combinations(range(size),2):
                types={x^y for x,u in enumerate(pairs[i]) for y,v in enumerate(pairs[j])
                       if colors[tuple(sorted((u,v)))]==c}
                assert len(types)<=1
                signs[i,j]=next(iter(types),0)
            switches=[0]+[signs[0,i] for i in range(1,size)]
            masks.append(sum(val for (i,j),val in signed_pairs(size).items() if signs[i,j]^switches[i]^switches[j]))
            order.extend(v for pair,flip in zip(pairs,switches) for v in (pair[::-1] if flip else pair))
        state=seed(*sizes,*masks)
        for x,y in combinations(range(27),2):
            assert not state.g[1-colors[tuple(sorted((order[x],order[y])))]][x]>>y&1
        a,b=sizes;A=set(order[1:1+2*a]);B=set(order[1+2*a:])
        d=a*a-sum(colors[tuple(sorted(e))] for e in combinations(A,2))
        e=b*b-sum(1-colors[tuple(sorted(t))] for t in combinations(B,2))
        U=sum(set(t)<=A for t,c in data);V=sum(set(t)<=B for t,c in data)
        R=sum(c for t,c in data);H=len(data)-R
        assert R==a*a+b*(b-1)-d+e-2*V and H==b*b+a*(a-1)-e+d-2*U
        charge={x:2*sum(c for t,c in data if x in t)-(a+b) for x in range(27)}
        assert 2*(d+e)==2*(a+b)-sum(charge[x] for x in A)+sum(charge[x] for x in B)
    print("all 27 rooted normalizations and neighborhood count identities agree with the affine no-sail coloring",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("n",type=int,choices=(27,31,33))
    p.add_argument("--balanced",action="store_true")
    p.add_argument("--maximal-links",type=int,choices=(3,4))
    p.add_argument("--pairs",type=int,nargs="*",help="flat pairs of normalized masks to test")
    p.add_argument("--write-orbits",type=Path)
    p.add_argument("--catalog",type=Path,help="enumerate pairs from a precomputed orbit catalog")
    p.add_argument("--packing",type=Path,help="balanced case: require the eight-block packing on both sides")
    p.add_argument("--slice",nargs=2,type=int,default=(0,1))
    p.add_argument("--limit",type=int)
    p.add_argument("--out",type=Path)
    p.add_argument("--budget",type=int,default=8000)
    args=p.parse_args()
    if args.n==27:
        control();raise SystemExit
    n=args.n;a=8;b=(n-1)//2-a
    if args.write_orbits:
        rows={k:orbits(k) for k in sorted({a,b})}
        print({k:len(v) for k,v in rows.items()},flush=True)
        args.write_orbits.write_text(json.dumps(rows,separators=(",",":"))+"\n")
    flat=args.pairs or []
    assert len(flat)%2==0 and (not args.balanced or n==33) and not (flat and args.catalog)
    if args.catalog:
        table=json.loads(args.catalog.read_text())
        lefts=[m for m,num in table[str(a)]];rights=[m for m,num in table[str(b)]]
        if args.packing:
            assert args.balanced
            maxima=json.loads(args.packing.read_text())[str(a)]
            lefts=[m for m in lefts if maxima[str(m)]>=8];rights=lefts
        cases=[(x,y) for x in lefts for y in rights if a!=b or x<=y]
    else:
        cases=list(zip(flat[::2],flat[1::2]))
    priors=lib["degree_profiles"](n)
    if n==31:
        assert min(p[7]+p[8] for p in priors)>=19
    else:
        assert all(p[8] or p[7]==33 or p[9]==33 for p in priors)
    report={}
    for idx,(left,right) in enumerate(cases[:args.limit]):
        if idx%args.slice[1]!=args.slice[0]:continue
        state=seed(a,b,left,right)
        seed_colors=[row[:] for row in state.g]
        bounds=[(8,8)]*n if args.balanced else [(8,8)]+[(5 if n==31 else 6,10)]*(n-1)
        try:
            state.propagate(bounds)
            result=host["solve"](state,bounds,"cadical195",args.budget,clique_cuts=True,maximal_links=args.maximal_links,
                                 density_roots=1 if args.maximal_links else 0,symmetries=symmetry(a,b),
                                 center_sides=(a,b,seed_colors))
        except lib["Impossible"] as err:
            result=(str(err),0)
        report[str(idx)]=[left,right,*result]
        if len(cases)<100 or idx%100==args.slice[0] or result[0]=="SAT":
            print(n,left,right,result,flush=True)
    if args.out:
        args.out.write_text(json.dumps(report,separators=(",",":"))+"\n")
