"""Select a maximum-hit seven-block center, testing all its saturated spokes together."""
import argparse
from collections import Counter
from itertools import combinations, permutations
import json
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent
edge=runpy.run_path(str(HERE/"diamond-maxedge31.py"))
native=runpy.run_path(str(HERE/"diamond-seven-center31.py"))
needed=runpy.run_path(str(HERE/"maximum-seven-incidences.py"))["required_hits"]
lib=native["lib"]
host=native["host"]
six_pairs=list(combinations(range(6),2))


def supported(frontier):
    result={}
    for b in range(7,11):
        gs=edge["shapes"](7,b,7)
        pending=range(len(gs))
        if b<=8:
            pending=frontier[f"7/7,{b}"]["pending"]
            assert len(gs)==frontier[f"7/7,{b}"]["total"]
        allowed=set()
        for i in pending:
            for p in permutations(range(6)):
                allowed.add(sum(1<<k for k,(u,v) in enumerate(six_pairs) if gs[i][p[u]]>>p[v]&1))
        result[b]=allowed
    return result


def density_caps():
    caps={}
    for d in range(1,7):
        path=HERE/f"conditional31-seven-min-d{d}.json"
        if not path.exists():continue
        data=json.loads(path.read_text())
        assert data["order"]==31 and data["tested"]==94 and data["maximumOwnCodegree"]==7 and data["nativeMinimumDeficit"]==[[7,d]]
        caps[d]={tuple(p.get(str(15-i if flip else i),0) for i in range(11))
                 for p in data["signedProfiles"] for flip in (False,True)}
    def cap(p):
        m=p[7]+p[8];u=p[6]+p[9];v=p[5]+p[10]
        return min([5,(6*m-12*u-40*v)//m]+[d-1 for d,rows in caps.items() if p not in rows])
    return cap


def root_table(state,profiles,classes,edges,pool,formula,thresholds,triples,dense=None,fixed=None,opposite_edges=False):
    table=runpy.run_path(str(HERE/"diamond-root-types.py"))["local_table"]
    side=set(range(1,15))
    counts=[]
    def add_counter(lits,fixed):
        counts.append((fixed,len(lits),thresholds(lits),thresholds([-v for v in lits])))
    tracked=(5,6,7,9,10)
    for d in tracked:
        add_counter([classes[x,d] for x in sorted(side) if (x,d) in classes],
                    sum(v==d for x,v in (fixed or {}).items() if x in side))
    variables=[];fixed=0
    for u,v in combinations(sorted(side),2):
        if state.g[1][u]>>v&1:fixed+=1
        elif not (state.g[0][u]>>v&1):variables.append(edges[u][v])
    add_counter(variables,fixed)
    add_counter([v for v,(t,c) in triples.items() if not c and set(t)<=side],
                sum(not c and set(t)<=side for t,c in state.blocks.items()))
    if opposite_edges:
        opposite=set(range(1,31))-side
        optional=[-edges[x][y] for x,y in combinations(sorted(opposite),2)
                  if not (state.g[0][x]|state.g[1][x])>>y&1]
        add_counter(optional,sum(bool(state.g[0][x]>>y&1) for x,y in combinations(sorted(opposite),2)))
    choices={}
    for sel,p in profiles:
        population=tuple((d,v) for d,v in enumerate(p) if v)
        flags=set()
        for R,e,H in table(population,7,7,False):
            by_degree=dict(zip((d for d,v in population),R))
            if dense is None and by_degree.get(7,0)+by_degree.get(8,0)<needed(p):continue
            if dense is not None and 49-e[1]>dense(p):continue
            vector=tuple(by_degree.get(d,0) for d in tracked)+(e[1],H[1])+((e[0],) if opposite_edges else ())
            if any(not f<=x<=f+n for x,(f,n,_,_) in zip(vector,counts)):continue
            if vector not in choices:
                flag=pool.id();choices[vector]=flag
                for x,(f,n,yes,no) in zip(vector,counts):
                    q=x-f
                    if q<n:formula.append([-flag,-yes[q]])
                    if q:formula.append([-flag,-no[n-q]])
            flags.add(choices[vector])
        formula.append([-sel,*sorted(flags)])


def callback(mask,allowed,local_types=False,dense=None):
    signs=native["sides"]["signed_pairs"](7)
    def partner(x,j):
        i,bit=divmod(x-1,2)
        flip=int(bool(mask&signs.get(tuple(sorted((i,j))),0)))
        return 1+2*j+(bit^flip)
    def impose(state,bounds,roots,profiles,classes,edges,pool,formula,thresholds,triples):
        assert roots==1 and bounds[0]==(7,7)
        profiles=list(profiles)
        if local_types:root_table(state,profiles,classes,edges,pool,formula,thresholds,triples,dense)
        if dense is not None:
            free=[];known=0
            for i,j in combinations(range(7),2):
                for bit in (0,1):
                    x=1+2*i+bit;y=partner(x,j)
                    if state.g[0][x]>>y&1:known+=1
                    elif not (state.g[1][x]>>y&1):free.append(-edges[x][y])
            counts=thresholds(free)
            for selected,prof in profiles:
                bound=dense(prof)-known
                if bound<0:formula.append([-selected])
                elif bound<len(free):formula.append([-selected,-counts[bound]])
        flags=[]
        for x in range(1,15):
            others=[partner(x,j) for j in range(7) if j!=(x-1)//2]
            incident=[edges[x][v] for v in others if not state.g[1][x]>>v&1]
            if any(state.g[0][x]>>v&1 for v in others):
                continue
            sat=pool.id()
            formula.extend([[-sat,k] for k in incident])
            formula.append([sat]+[-k for k in incident])
            for b in (5,6):
                if (x,b) in classes:formula.append([-sat,-classes[x,b]])
            hit=pool.id()
            flags.append(hit)
            formula.append([-hit,sat])
            formula.append([-hit]+[classes[x,b] for b in (7,8) if (x,b) in classes])
            definite=0
            optional=[]
            for i,(a,b) in enumerate(six_pairs):
                u,v=others[a],others[b]
                if state.g[1][u]>>v&1:definite|=1<<i
                elif not (state.g[0][u]>>v&1):optional.append((i,edges[u][v]))
            for bits in range(1<<len(optional)):
                word=definite|sum(1<<i for j,(i,k) in enumerate(optional) if bits>>j&1)
                bad=[b for b in allowed if (x,b) in classes and word not in allowed[b]]
                if not bad:continue
                exclude=[-k if bits>>j&1 else k for j,(i,k) in enumerate(optional)]
                for b in bad:formula.append([-sat,-classes[x,b],*exclude])
        if dense is not None:return
        negatives=thresholds([-v for v in flags])
        for sel,profile in profiles:
            n=needed(profile)
            formula.append([-sel] if n>len(flags) else [-sel,-negatives[len(flags)-n]])
    return impose


def prepare(mask):
    state=lib["State"](31)
    for i in range(15):state.block((0,1+2*i,2+2*i),int(i<7))
    signs=native["sides"]["signed_pairs"](7)
    for i,j in combinations(range(7),2):
        flip=int(bool(mask&signs.get((i,j),0)))
        for bit in (0,1):state.paint(1+2*i+bit,1+2*j+(bit^flip^1),0)
    bounds=[(7,7)]+[(5,10)]*30
    native["support"](state,bounds,lib["Impossible"])
    return state,native["pivot"]["tighten31"](state,bounds,lib["Impossible"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("frontier",type=Path);p.add_argument("out",type=Path)
    p.add_argument("--slice",type=int,nargs=2,default=(0,1))
    p.add_argument("--indices",type=int,nargs="+");p.add_argument("--budget",type=int,default=16000)
    p.add_argument("--archive",type=Path);p.add_argument("--local-types",action="store_true")
    p.add_argument("--density",action="store_true")
    z=p.parse_args()
    allowed=supported(json.loads(z.frontier.read_text()))
    masks=json.loads((HERE/"neighborhood-orbits-31.json").read_text())["7"]
    profiles=json.loads((HERE/"conditional-31-maximum-seven.json").read_text())["signedProfiles"]
    populations={tuple(p.get(str(15-d if flip else d),0) for d in range(11)) for p in profiles for flip in (0,1)}
    rows={};dense=density_caps() if z.density else None
    for i in (z.indices or range(len(masks)))[z.slice[0]::z.slice[1]]:
        mask=masks[i][0]
        try:
            state,bounds=prepare(mask)
            rows[i]=host["solve"](state,bounds,"glucose4",z.budget,z.archive/f"g{i}" if z.archive else None,
                profiles=populations,profile_roots=1,profile_choice_callback=callback(mask,allowed,z.local_types,dense),
                maximum_codegree=7,codegree_roots=1,clique_cuts=True,maximal_links=4,tight_four=True,
                high_neighborhoods=True)
        except lib["Impossible"] as err:rows[i]=["propagation: "+str(err),0]
        z.out.write_text(json.dumps(rows,separators=(",",":"))+"\n")
    print(Counter(v[0] for v in rows.values()),flush=True)
