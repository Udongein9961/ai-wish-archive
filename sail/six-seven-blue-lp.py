"""Exact separation of fractional blue-block packings outside the six red roots."""
import argparse
import gzip
import json
from collections import Counter
from itertools import combinations
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/".sail-deps"))
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,hstack

PAIRS=list(combinations(range(27),2))
PRIVATE=[x for x in range(64) if x.bit_count()==2]


def model(free,red_stars=False,side=False):
    masks=PRIVATE+free
    free_at_root=[[x for x in range(15,27) if masks[x]>>i&1] for i in range(6)]
    degrees=[5+len(c)//2 for c in free_at_root]
    forced=set()
    for i,c in enumerate(free_at_root):
        if len(c)==2:
            patterns=[[tuple(c)]]
        else:
            a,b,c,d=c
            patterns=[[(a,b),(c,d)],[(a,c),(b,d)],[(a,d),(b,c)]]
        good=[z for z in patterns if all(masks[a]&masks[b]==1<<i for a,b in z)]
        assert good
        if len(good)==1:
            forced.update(good[0])
    counts=Counter(degrees)
    profiles=set()
    for row in PROFILE_DATA:
        for flip in (False,True):
            left=tuple(row.get(str(16-r if flip else r),0)-counts[r] for r in range(6,11))
            if min(left)>=0:profiles.add(left)
    # Build columns from all blue Steiner blocks that meet the outside set
    # at least twice; a pair receives one unit if its unique block is blue.
    incidence=[[] for _ in range(27)]
    pair={p:[] for p in PAIRS}
    stars={(k,x):[] for k in range(6) for x in range(27) if not masks[x]>>k&1}
    nvars=0
    blue_blocks=[]
    for tri in combinations(range(27),3):
        x,y,z=tri
        if masks[x]|masks[y]|masks[z]!=63 or any(p in forced for p in combinations(tri,2)):
            continue
        if x>=15 and (masks[x]&masks[y]&masks[z]).bit_count()>=2:continue
        for v in tri:incidence[v].append(nvars)
        for p in combinations(tri,2):pair[p].append(nvars)
        if red_stars:blue_blocks.append((None,tri,nvars))
        nvars+=1
    for x,y in PAIRS:
        if (x,y) in forced:continue
        for k in range(6):
            if (masks[x]|masks[y])>>k&1:continue
            stars[k,x].append(nvars);stars[k,y].append(nvars)
            if red_stars:blue_blocks.append((k,(x,y),nvars))
            pair[x,y].append(nvars);nvars+=1
    marked=[]
    if red_stars:
        for k,group in enumerate(free_at_root):
            for x,y in combinations(group,2):
                if masks[x]&masks[y]==1<<k:
                    marked.append((k,x,y,nvars));nvars+=1
    inner=[]
    if side:
        assert red_stars
        low=degrees.index(min(degrees))
        U=[x for x in range(27) if not masks[x]>>low&1]
        avoid={(x,y) for x in range(15) for y in range(15,27) if masks[x]&masks[y]==masks[x]}
        for t in combinations(U,3):
            x,y,z=t
            if masks[x]&masks[y]&masks[z] or any(p in avoid for p in combinations(t,2)):continue
            inner.append((t,nvars));nvars+=1
    choice=[[nvars+5*x+j for j in range(5)] for x in range(27)]
    nvars+=135
    profiles=sorted(profiles)
    lambdas=list(range(nvars,nvars+len(profiles)))
    nvars+=len(profiles)
    rows=[];cols=[];vals=[];limits=[]
    def row(items,b,eq=False):
        rr=len(limits);limits.append(b)
        if eq:limits.append(-b)
        for v,c in items:
            if c:
                rows.append(rr);cols.append(v);vals.append(c)
                if eq:rows.append(rr+1);cols.append(v);vals.append(-c)
    def ones(variables,c=1):return [(v,c) for v in variables]
    row(ones(lambdas),1,True)
    for x,m in enumerate(masks):
        row(ones(choice[x]),1,True)
        row(ones(incidence[x])+[(v,r-10-m.bit_count()) for r,v in enumerate(choice[x],6)],0,True)
    for j in range(5):
        row([(cs[j],1) for cs in choice]+[(v,-p[j]) for v,p in zip(lambdas,profiles)],0,True)
    for key,vs in stars.items():row(ones(vs),1,True)
    for (x,y),vs in pair.items():
        known_blue=x<15<=y and masks[x]&masks[y]==masks[x]
        row(ones(vs),1,known_blue)
    for k,d in enumerate(degrees):
        for x,m in enumerate(masks):
            if m>>k&1:
                others=[y for y,t in enumerate(masks) if y!=x and t>>k&1]
                # w_R(k,x)=s_x-1+number of red pairs from x to these other outside points.
                blue=[v for y in others for v in pair[tuple(sorted((x,y)))]]
                constant=m.bit_count()-1+len(others)
                row(ones(blue,-1),d-constant)
                row(ones(blue,-1)+[(v,-r) for r,v in enumerate(choice[x],6)],-constant)
            else:
                others=[y for y,t in enumerate(masks) if y!=x and not t>>k&1]
                blue=[v for y in others for v in pair[tuple(sorted((x,y)))]]
                row(ones(blue),16-d)
                row(ones(blue)+[(v,r) for r,v in enumerate(choice[x],6)],16)
    if red_stars:
        def blueedge(x,y):return pair[tuple(sorted((x,y)))]
        def knownblue(x,y):
            x,y=sorted((x,y))
            return x<15<=y and masks[x]&masks[y]==masks[x]
        for k,group in enumerate(free_at_root):
            for x in group:
                row([(v,1) for j,a,b,v in marked if j==k and x in (a,b)],1,True)
        for k,x,y,v in marked:
            row([(v,1)]+ones(blueedge(x,y)),1)
            for z,m in enumerate(masks):
                if z not in (x,y) and m>>k&1:
                    row([(v,1)]+ones(blueedge(x,z),-1)+ones(blueedge(y,z),-1),0)
        for k,points,v in blue_blocks:
            for z,m in enumerate(masks):
                if z in points or (k is not None and m>>k&1):continue
                other=[a for a in points if not knownblue(a,z)]
                if len(other)==1:row([(v,1)]+ones(blueedge(z,other[0])),1)
                if not other:row([(v,1)],0)
    if side:
        def dsum(U,sign):
            return [(v,sign*r) for x in U for r,v in enumerate(choice[x],6)]
        red_total=[(v,(sum(degrees)+sum((j+6)*p[j] for j in range(5)))//3)
                   for v,p in zip(lambdas,profiles)]
        for k,r in enumerate(degrees):
            side_points=[x for x in range(27) if not masks[x]>>k&1]
            h=len(side_points);g=16-r;assert h==2*g
            pairs=h*(h-1)//2
            bs=[v for x,y in combinations(side_points,2) for v in blueedge(x,y)]
            # E=pairs-B, F=sum red degrees on this side, M=total red minus r.
            # Numbers of red blocks on exactly one, two, three side points are
            # 3M-2F+E, 3F-3M-2E, M-F+E respectively.
            a=[(v,-3*c) for v,c in red_total]+dsum(side_points,2)+ones(bs)
            row(a,pairs-3*r)
            a=[(v,3*c) for v,c in red_total]+dsum(side_points,-3)+ones(bs,-2)
            row(a,3*r-2*pairs)
            a=red_total+dsum(side_points,-1)+ones(bs,-1)
            max_internal={18:35,20:42}[h]
            row(a,max_internal+r-pairs)
            row([(v,-c) for v,c in a],pairs-r)
            row(ones(bs),pairs-g*(g-1))
            if g%2==0:
                a=[(v,3*c) for v,c in red_total]+dsum(side_points,-3)+ones(bs,-1)
                row(a,3*r-pairs-g*g)
            if k==low:
                row(ones([v for t,v in inner])+[(v,-c) for v,c in red_total]
                    +dsum(side_points,1)+ones(bs),pairs-r,True)
        for x in U:
            bs=[v for y in U if y!=x for v in blueedge(x,y)]
            at=[v for t,v in inner if x in t]
            row(ones(at,2)+ones(bs),len(U)-1)
            row(ones(at,-1)+ones(bs,-1)+dsum([x],-1),1-len(U))
        for x,y in combinations(U,2):
            vs=[v for t,v in inner if x in t and y in t]
            row(ones(vs)+ones(blueedge(x,y))+[(v,1) for k,a,b,v in marked if (a,b)==(x,y)],1)
    mat=coo_matrix((vals,(rows,cols)),shape=(len(limits),nvars),dtype=np.int64).tocsr()
    return mat,np.array(limits,dtype=np.int64)


def check(mat,rhs,dual,mass=204):
    assert dual.dtype==np.int64 and min(dual)>=0
    # A dual of total mass at most 1e8 and matrix/rhs entries of size at most 512
    # is well inside signed int64. A real host has at most 176 selected blue
    # blocks, 27 degree choices, and unit profile mass.
    assert sum(map(int,dual))<=100_000_000 and max(abs(mat.data))<=512 and max(abs(rhs))<=512
    scores=np.asarray(dual@mat).ravel()
    lower=min(0,int(min(scores)))*mass
    upper=int(dual@rhs)
    assert lower>upper,(lower,upper)
    return lower,upper


def solve(mat,rhs,mass=204):
    N=mat.shape[1]
    lp=linprog([0]*N+[1],A_ub=hstack([mat,-np.ones((len(rhs),1))],format="csc"),b_ub=rhs,
               bounds=(0,None),method="highs")
    if not lp.success:return "unknown",None
    if lp.fun<1e-8:return "open",None
    for scale in (1_000_000,20_000_000,90_000_000):
        dy=np.maximum(0,np.rint(-scale*lp.ineqlin.marginals)).astype(np.int64)
        try:check(mat,rhs,dy,mass)
        except AssertionError:continue
        return "excluded",[(int(i),int(dy[i])) for i in np.flatnonzero(dy)]
    return "unknown",None


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path)
    p.add_argument("--sevens",nargs="+",type=int,default=[2,3])
    p.add_argument("--limit",type=int)
    p.add_argument("--out",type=Path)
    p.add_argument("--replay",type=Path)
    p.add_argument("--book",type=Path,help="append a certificate or open status after each case")
    p.add_argument("--slice",nargs=2,type=int,default=(0,1))
    p.add_argument("--red-stars",action="store_true")
    p.add_argument("--side",action="store_true",help="also track red blocks internal to a smallest-degree root's blue neighborhood")
    opt=p.parse_args()
    if opt.side:opt.red_stars=True
    mass=258 if opt.side else 216 if opt.red_stars else 204
    data=json.loads((HERE/"six-general-33-max7.json").read_text())["signatures"]
    PROFILE_DATA=json.loads((HERE/"neighbor-types-33.json").read_text())["signedProfiles"]
    if opt.replay:
        if opt.replay.suffix==".gz":
            with gzip.open(opt.replay,"rt",encoding="ascii") as f:
                records=[json.loads(line) for line in f]
            assert len({i for i,_,_ in records})==len(records)
            saved={"excluded":{i:w for i,tag,w in records if tag=="excluded"}}
        else:saved=json.loads(opt.replay.read_text())
        for key,weights in saved["excluded"].items():
            mat,rhs=model(data[int(key)],opt.red_stars,opt.side)
            dy=np.zeros(len(rhs),dtype=np.int64)
            for i,w in weights:dy[i]=w
            check(mat,rhs,dy,mass)
        print("integer separations replayed",len(saved["excluded"]))
    else:
        ids=json.loads(opt.input.read_text()) if opt.input else range(len(data))
        ids=[i for i in ids if sum(m.bit_count() for m in data[i])//2-6 in opt.sevens]
        res,step=opt.slice
        assert 0<=res<step
        ids=ids[res::step]
        if opt.limit:ids=ids[:opt.limit]
        out={"open":[],"unknown":[],"excluded":{}}
        if opt.book and opt.book.exists():
            with gzip.open(opt.book,"rt",encoding="ascii") as f:
                for i,tag,w in map(json.loads,f):
                    if tag=="excluded":out[tag][i]=w
                    else:out[tag].append(i)
        done=set(out["excluded"])|set(out["open"])|set(out["unknown"])
        assert done<=set(ids)
        for i in ids:
            if i in done:continue
            status,cert=solve(*model(data[i],opt.red_stars,opt.side),mass=mass)
            if cert:out[status][i]=cert
            else:out[status].append(i)
            if opt.book:
                with gzip.open(opt.book,"at",encoding="ascii",compresslevel=5) as f:
                    f.write(json.dumps([i,status,cert],separators=(",",":"))+"\n")
        if opt.out:opt.out.write_text(json.dumps(out,separators=(",",":"))+"\n")
        print({k:len(v) for k,v in out.items()},flush=True)
