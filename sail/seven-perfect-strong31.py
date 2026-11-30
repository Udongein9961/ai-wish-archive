"""Enumerate strong sides with sixteen saturated spokes under minimum weak deficit five."""
import argparse
from functools import lru_cache
from itertools import combinations, permutations
import json
from pathlib import Path
import runpy
import numpy as np

HERE=Path(__file__).resolve().parent
core=runpy.run_path(str(HERE/"seven-side-deficit31.py"))
six=list(combinations(range(6),2))


def catalogs(seed):
    table=np.zeros(1<<15,dtype=np.uint8)
    for bit,a,b in [(1,7,8),(2,8,8)]:
        graphs=core["edge"]["shapes"](a,b,7)
        ids=seed["7/7,8"]["pending"] if bit==1 else range(len(graphs))
        for i in ids:
            g=graphs[i]
            for p in permutations(range(6)):
                w=sum(1<<j for j,(u,v) in enumerate(six) if g[p[u]]>>p[v]&1)
                table[w]|=bit
    return table


def packing_bounds(deleted,edges):
    # The 16 by 16 graph is fixed by the perfect matching of deletions.
    n=len(deleted)
    rows=np.tile(np.array([1<<(x^1) for x in range(16)],dtype=np.uint16),(n,1))
    for (x,y),t in edges.items():
        keep=(deleted&np.uint64(t))==0
        rows[:,x]|=keep.astype(np.uint16)<<y
        rows[:,y]|=keep.astype(np.uint16)<<x
    available=np.zeros(n,dtype=np.uint16)
    degree=np.zeros((n,16),dtype=np.uint8)
    pairs=np.zeros((n,16),dtype=np.uint16)
    candidates=[]
    for u,v,w in combinations(range(16),3):
        tri=(1<<u)|(1<<v)|(1<<w)
        possible=((rows[:,u]&((1<<v)|(1<<w)))==0)&((rows[:,v]&(1<<w))==0)
        possible&=(rows[:,u]|rows[:,v]|rows[:,w])==(65535^tri)
        which=np.flatnonzero(possible)
        candidates.append(possible)
        if not len(which):continue
        available[which]+=1
        for x in (u,v,w):
            pairs[which,x]|=tri^(1<<x)
            degree[which,x]+=1
    pc=np.fromiter((v.bit_count() for v in range(65536)),dtype=np.uint8)
    bound=np.minimum(available,np.minimum(degree,pc[pairs]//2).sum(axis=1)//3)
    return bound,np.array(candidates,dtype=bool).T


TRIS=list(combinations(range(16),3))
PAIR_IDS={p:i for i,p in enumerate(combinations(range(16),2))}
TRI_MASKS=[sum(1<<PAIR_IDS[e] for e in combinations(t,2)) for t in TRIS]


def packing_exists(indices,need):
    masks=[TRI_MASKS[i] for i in indices]
    conflict=[sum(1<<j for j,b in enumerate(masks) if a&b) for a in masks]
    def can(current,k):
        if k<=0:return True
        if current.bit_count()<k:return False
        # An isolated candidate can always be taken. Otherwise branch on a
        # candidate having many incompatible triples, trying exclusion first.
        live=[i for i in range(len(masks)) if current>>i&1]
        sizes=[(conflict[i]&current).bit_count() for i in live]
        if 1 in sizes:
            i=live[sizes.index(1)]
            return can(current^(1<<i),k-1)
        i=live[sizes.index(max(sizes))]
        return can(current^(1<<i),k) or can(current&~conflict[i],k-1)
    return can((1<<len(masks))-1,need)


def enumerate_side(mask,table,packing=False,all_examples=False,envelope=False,targets=None,packing_floor=None,
                   packing_upper_only=False):
    signs=core["native"]["signed_pairs"](8)
    edges={}
    for u in range(16):
        i,k=divmod(u,2)
        for j in range(i+1,8):
            flip=int(bool(mask&signs.get((i,j),0)))
            edges[u,2*j+(k^flip)] = 1<<len(edges)
    assert len(edges)==56
    def bit(x,y):
        if x//2==y//2:return 0
        return edges.get(tuple(sorted((x,y))))
    neighbors=[[y for y in range(16) if bit(x,y)] for x in range(16)]
    assert all(len(ls)==7 for ls in neighbors)
    @lru_cache(None)
    def match(vertices):
        if not vertices:return (0,)
        x=(vertices&-vertices).bit_length()-1
        return tuple(bit(x,y)|tail for y in neighbors[x] if vertices>>y&1
                     for tail in match(vertices^(1<<x)^(1<<y)))
    deleted=np.array(match((1<<16)-1),dtype=np.uint64)
    original=len(deleted)
    def mask_for(vs):
        w=0
        for x,y in combinations(vs,2):
            t=bit(x,y)
            if t is None:return None
            w|=t
        return w
    bad=set()
    for vs in combinations(range(16),5):
        t=mask_for(vs)
        if t is not None:bad.add(t)
    for tri in combinations(range(16),3):
        t=mask_for(tri)
        if t is None:continue
        common=[mask_for((*tri,x)) for x in range(16) if x not in tri]
        for a,b,c in combinations((v for v in common if v is not None),3):
            bad.add(a|b|c)
    for t in sorted(bad,key=int.bit_count):
        deleted=deleted[(deleted&np.uint64(t))!=0]
        if not len(deleted):break
    # A blue clique cannot include both vertices of a marked pair. For the
    # other sets, all potential red edges must be among the deleted matching.
    for vs in combinations(range(16),6):
        if not len(deleted):break
        if len({v//2 for v in vs})!=6:continue
        w=sum(bit(x,y) or 0 for x,y in combinations(vs,2))
        if w.bit_count()<=3:
            deleted=deleted[(deleted&np.uint64(w))!=np.uint64(w)]
    geometry=len(deleted)
    forced8=np.zeros(geometry,dtype=np.uint8)
    allowed8=np.zeros(geometry,dtype=np.uint8)
    viable=np.ones(geometry,dtype=bool)
    for x,ns in enumerate(neighbors):
        for y in ns:
            selected=np.flatnonzero((deleted&np.uint64(bit(x,y)))!=0)
            if not len(selected):continue
            others=[v for v in ns if v!=y]
            word=np.zeros(len(selected),dtype=np.uint16)
            for j,(u,v) in enumerate(combinations(others,2)):
                t=bit(u,v)
                if t is not None:word|=np.where((deleted[selected]&np.uint64(t))==0,1<<j,0).astype(np.uint16)
            kinds=table[word]
            viable[selected]&=kinds!=0
            forced8[selected]+=(kinds==2)
            allowed8[selected]+=((kinds&2)!=0)
    out={}
    if packing or envelope:
        retained=np.flatnonzero(viable)
        upper,candidates=packing_bounds(deleted[retained],edges)
        if packing_floor is not None:
            found=[]
            for j in np.flatnonzero(upper>=packing_floor):
                if packing_upper_only or packing_exists(np.flatnonzero(candidates[j]),packing_floor):
                    pos=retained[j]
                    found.append([int(deleted[pos]),int(forced8[pos]),int(allowed8[pos])])
            return dict(whole=len(deleted),viable=len(retained),found=found,upperOnly=packing_upper_only)
        if envelope:
            # A tip with block degree >=9 also meets the hereditary diamond
            # condition and its smaller mate capacity embeds in the 8/8 list.
            # Taking it as an 8-tip is therefore a valid relaxation.
            maxima=[13]*17
            for j in np.argsort(upper)[::-1]:
                cap=int(upper[j])
                if cap<=13:break
                pos=retained[j];start=int(forced8[pos]);end=int(allowed8[pos])+1
                low=min(maxima[start:end])
                if cap<=low:continue
                tri=np.flatnonzero(candidates[j])
                while cap>low and not packing_exists(tri,cap):cap-=1
                for h in range(start,end):maxima[h]=max(maxima[h],cap)
            return maxima
        passed={}
        for e,high,needed in targets or ((8,5,14),(20,11,16),(26,14,17)):
            permitted=(forced8[retained]<=high)&(allowed8[retained]>=high)&(upper>=needed)
            yes=[]
            for j in np.flatnonzero(permitted):
                if packing_exists(np.flatnonzero(candidates[j]),needed):
                    yes.append(int(deleted[retained[j]]))
            passed[e]=[len(yes),yes if all_examples else yes[:3],int(np.count_nonzero(permitted))]
        return [original,geometry,passed]
    for even in (8,20,26):
        n=1+even//2
        chosen=deleted[viable&(forced8<=n)&(allowed8>=n)]
        out[even]=[len(chosen),[int(x) for x in chosen[:3]]]
    return [original,geometry,out]


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed",type=Path);parser.add_argument("out",type=Path)
    parser.add_argument("--slice",type=int,nargs=2,default=(0,1))
    parser.add_argument("--packing",action="store_true")
    parser.add_argument("--all-examples",action="store_true")
    parser.add_argument("--envelope",action="store_true")
    parser.add_argument("--odd-four",action="store_true")
    parser.add_argument("--indices",nargs="+",type=int)
    parser.add_argument("--packing-floor",type=int)
    parser.add_argument("--upper-only",action="store_true")
    args=parser.parse_args()
    targets=((5,4,14),(11,7,15),(17,10,16),(23,13,17),(14,8,15)) if args.odd_four else None
    if targets:assert args.packing and not args.envelope
    masks=json.loads((HERE/"neighborhood-orbits-31.json").read_text())["8"]
    table=catalogs(json.loads(args.seed.read_text()))
    rows={}
    for i in (args.indices if args.indices is not None else range(len(masks)))[args.slice[0]::args.slice[1]]:
        rows[i]=enumerate_side(masks[i][0],table,args.packing or args.packing_floor is not None,
                               args.all_examples,args.envelope,targets,args.packing_floor,args.upper_only)
        args.out.write_text(json.dumps(rows,separators=(",",":"))+"\n")
    if args.packing_floor is not None:print(sum(len(v["found"]) for v in rows.values()),flush=True)
    elif args.envelope:print([max(v[h] for v in rows.values()) for h in range(17)],flush=True)
    else:print({e:sum(v[2][e][0] for v in rows.values()) for e in ([x[0] for x in targets] if targets else (8,20,26))},flush=True)
