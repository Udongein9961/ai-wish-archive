"""Orbit split on the blue mates of adjacent cycle edges in the remaining disjoint-mate case."""
from itertools import combinations,permutations,product
from pathlib import Path
from threading import Timer
import argparse
import gzip
import json
import runpy

HERE=Path(__file__).resolve().parent
core=runpy.run_path(str(HERE/'common-five-cycle.py'));one=core['one']


def setup(i,depth):
    key=list(core['cases'](33,0))[i]
    st,bounds=core['preparation'](33,0,key)
    ring=(3,5,7,4,6)
    edges=[tuple(sorted((ring[j],ring[(j+1)%5]))) for j in range(depth)]
    def candidates(a,b):
        if st.free[a]>>b&1:return list(one['lib']['lib']['bits'](st.candidates(a,b,0)))
        return [next(z for z in t if z not in (a,b)) for t,c in st.blocks.items() if not c and a in t and b in t]
    choices=[candidates(*e) for e in edges]
    marks={tuple(sorted(x for x in t if x<8)):next(x for x in t if x>=8)
           for t,c in st.blocks.items() if c and sum(x<8 for x in t)==2}
    actions=[]
    for roots in permutations(range(3)):
        for rim in permutations(range(3,8)):
            for free in permutations((31,32)):
                p=list(roots+rim)+list(range(8,31))+list(free)
                image=lambda e:tuple(sorted(p[x] for x in e))
                if set(map(image,edges))!=set(edges) or any(image(e) not in marks for e in marks):continue
                for e,x in marks.items():p[x]=marks[image(e)]
                if any(bounds[x]!=bounds[p[x]] for x in range(33)):continue
                if any(st.blocks.get(tuple(sorted(p[x] for x in t)))!=c for t,c in st.blocks.items()):continue
                if any((st.g[c][x]>>y&1)!=(st.g[c][p[x]]>>p[y]&1) for x,y in combinations(range(33),2) for c in (0,1)):continue
                actions.append((p,tuple(edges.index(image(e)) for e in edges)))
    catalog=set()
    for raw in product(*choices):
        if any(raw[j]==raw[k] and set(edges[j])&set(edges[k]) for j,k in combinations(range(depth),2)):continue
        def apply(action):
            p,where=action
            row=[0]*depth
            for j,z in enumerate(raw):row[where[j]]=p[z]
            return tuple(row)
        catalog.add(min(map(apply,actions)))
    return key,edges,sorted(catalog)


def formula(key,edges,word):
    st,bounds=core['preparation'](33,0,key)
    for (x,y),z in zip(edges,word):
        if st.free[x]>>y&1:st.block((x,y,z),0)
        elif st.blocks.get(tuple(sorted((x,y,z))))!=0:raise one['lib']['lib']['Impossible']('fixed blue mate')
    st.propagate(bounds);one['lib']['support'](st,bounds,one['lib']['lib']['Impossible'])
    return one['lib']['host']['solve'](st,bounds,'glucose4',0,compile_only=True,neighborhoods=True,
        clique_cuts=True,maximal_links=4,tight_four=True,maximum_codegree=9,codegree_roots=8,seven_cap=True)[0]


def run(a):
    key,edges,rows=setup(a.index,a.depth)
    print(a.index,a.depth,'orbits',len(rows),flush=True)
    records={}
    if a.book.exists():
        with gzip.open(a.book,'rt') as fp:
            for i,d,j,word,tr in map(json.loads,fp):
                assert (i,d)==(a.index,a.depth) and tuple(word)==rows[j] and j not in records
                records[j]=tr
    if a.known:
        assert (a.index,a.depth)==(0,2)
        assert set(records)==set(range(a.slice[0],len(rows),a.slice[1]))-{0,3,6}
    for j,row in enumerate(rows):
        if j%a.slice[1]!=a.slice[0] or j in records and not a.replay:continue
        if a.known and j not in records:continue
        if a.count:continue
        try:f=formula(key,edges,row)
        except one['lib']['lib']['Impossible'] as exc:
            tr='propagation: '+str(exc)
            if a.replay:assert records[j]==tr
        else:
            if a.replay:one['checks']['check'](f,records[j]);continue
            with one['checks']['Solver'](name='glucose4',bootstrap_with=f,with_proof=True) as solver:
                timer=Timer(a.seconds,solver.interrupt);timer.start();solver.conf_budget(a.budget)
                try:status=solver.solve_limited(expect_interrupt=True)
                finally:timer.cancel();timer.join()
                if status is not False:print(j,'SAT' if status else 'budget',flush=True);continue
                tr=[]
                for l in solver.get_proof() or []:
                    if not l.startswith('d '):tr.append(l)
                    if l=='0':break
                if not tr or tr[-1]!='0':tr.append('0')
            one['checks']['check'](f,tr)
        if not a.replay:
            with gzip.open(a.book,'at') as fp:fp.write(json.dumps([a.index,a.depth,j,row,tr],separators=(',',':'))+'\n')
        print(j,len(tr) if isinstance(tr,list) else tr,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('index',type=int,choices=(0,1));p.add_argument('book',type=Path)
    p.add_argument('--depth',type=int,default=2);p.add_argument('--slice',type=int,nargs=2,default=(0,1))
    p.add_argument('--budget',type=int,default=18000);p.add_argument('--seconds',type=int,default=45)
    p.add_argument('--count',action='store_true');p.add_argument('--replay',action='store_true')
    p.add_argument('--known',action='store_true');run(p.parse_args())
