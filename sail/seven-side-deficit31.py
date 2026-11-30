"""Enumerate actual deleted edges in a dense native seven-block side in bounded batches."""
import argparse
from functools import lru_cache
from itertools import chain,combinations,permutations
from math import comb
from pathlib import Path
import json
import runpy
import numpy as np

HERE=Path(__file__).resolve().parent
edge=runpy.run_path(str(HERE/"diamond-maxedge31.py"))
native=runpy.run_path(str(HERE/"two-neighborhoods.py"))
PAIRS=list(combinations(range(6),2))


def permitted(seed):
    lookup=np.zeros(1<<15,dtype=np.uint8)
    for b in range(7,11):
        gs=edge["shapes"](7,b,7)
        ids=seed[f"7/7,{b}"]["pending"] if b<=8 else range(len(gs))
        for i in ids:
            g=gs[i]
            for p in permutations(range(6)):
                word=sum(1<<j for j,(a,c) in enumerate(PAIRS) if g[p[a]]>>p[c]&1)
                lookup[word]|=1<<(b-7)
    return lookup


@lru_cache(None)
def deletions(d):
    n=comb(42,d)
    a=np.fromiter(chain.from_iterable(combinations(range(42),d)),dtype=np.uint8,count=n*d).reshape(n,d)
    bits=np.uint64(1)<<a.astype(np.uint64)
    return a,np.bitwise_or.reduce(bits,axis=1,initial=np.uint64(0))


@lru_cache(None)
def side(mask):
    signs=native["signed_pairs"](7)
    def neighbor(x,j):
        i,v=divmod(x,2);flip=int(bool(mask&signs.get(tuple(sorted((i,j))),0)))
        return 2*j+(v^flip)
    # The marked mates are fixed, the 42 edges below can be deleted.
    opts={(u,neighbor(u,j)):pos for pos,(u,j) in enumerate((u,j) for u in range(14) for j in range(u//2+1,7))}
    def bit(u,v):
        i=opts.get(tuple(sorted((u,v))))
        return 1<<i if i is not None else (0 if u//2==v//2 else None)
    def diagram(points):
        bits=0
        for u,v in combinations(points,2):
            e=bit(u,v)
            if e is None:return None
            bits|=e
        return bits
    positive=set();negative=set()
    for vs in combinations(range(14),5):
        t=diagram(vs)
        if t is not None:positive.add(t)
    for vs in combinations(range(14),6):
        if len({v//2 for v in vs})<6:continue
        q=sum(bit(u,v) or 0 for u,v in combinations(vs,2))
        negative.add(q)
    for tri in combinations(range(14),3):
        t=diagram(tri)
        if t is None:continue
        possible={}
        for v in range(14):
            if v in tri:continue
            es=[bit(u,v) for u in tri]
            if None not in es:possible[v]=sum(es)
        for i,j,k in combinations(possible,3):positive.add(t|possible[i]|possible[j]|possible[k])
    incident=[];bases=[];flips=[]
    for x in range(14):
        group=[neighbor(x,j) for j in range(7) if j!=x//2]
        incident.append(sum(bit(x,v) for v in group))
        f=np.zeros(42,dtype=np.uint16);base=0
        for j,(u,v) in enumerate(combinations(group,2)):
            e=bit(u,v)
            if e:
                f[e.bit_length()-1]=1<<j;base|=1<<j
        bases.append(base);flips.append(f)
    def minimal(clauses):
        keep=[]
        for c in sorted(clauses,key=lambda x:(x.bit_count(),x)):
            if not any(k&c==k for k in keep):keep.append(c)
        return keep
    return incident,bases,flips,minimal(positive),minimal(negative)


def scan(mask,lookup,d,pure,avoid_words=None,high_cap=14,observe=None):
    inc,bases,flips,must_hit,forbid=side(mask)
    a,words=deletions(d);total=0;examples=[]
    for start in range(0,len(a),16384):
        ds=a[start:start+16384];w=words[start:start+16384]
        good=np.ones(len(w),dtype=np.bool_)
        for q in must_hit:good&=(w&np.uint64(q))!=0
        for q in forbid:
            if q.bit_count()<=d:good&=(w&np.uint64(q))!=q
        indices=np.flatnonzero(good);need_high=np.zeros(len(w),dtype=np.uint8)
        for x in range(14):
            if not len(indices):break
            sat=(w[indices]&np.uint64(inc[x]))==0
            if not sat.any():continue
            active=indices[sat]
            gw=bases[x]^np.bitwise_xor.reduce(flips[x][ds[active]],axis=1,initial=np.uint16(0))
            kinds=lookup[gw]
            if avoid_words is None:good[active]=(kinds&(3 if pure else 15))!=0
            else:
                low=((kinds&3)!=0)&~avoid_words[gw]
                need_high[active]+=~low
                good[active]=low|(((kinds&12)!=0)&(not pure))
                good[active]&=need_high[active]<=high_cap
            indices=np.flatnonzero(good)
        total+=len(indices)
        if observe is not None and len(indices):
            observe(inc,bases,flips,ds[indices],w[indices],d)
        if len(examples)<3:examples.extend(int(w[i]) for i in indices[:3-len(examples)])
    return [total,examples]


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("seed",type=Path);p.add_argument("out",type=Path)
    p.add_argument("--maximum",type=int,default=5);p.add_argument("--minimum",type=int,default=0)
    p.add_argument("--slice",type=int,nargs=2,default=(0,1));p.add_argument("--pure",action="store_true")
    z=p.parse_args()
    lookup=permitted(json.loads(z.seed.read_text()))
    masks=json.loads((HERE/"neighborhood-orbits-31.json").read_text())["7"]
    rows={}
    for i in range(z.slice[0],len(masks),z.slice[1]):
        rows[i]={d:scan(masks[i][0],lookup,d,z.pure) for d in range(z.minimum,z.maximum+1)}
        z.out.write_text(json.dumps(rows,separators=(",",":"))+"\n")
    print(len(rows),sum(v[0] for rs in rows.values() for v in rs.values()),flush=True)
