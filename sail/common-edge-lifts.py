"""Test all normalized rooted degree environments for a fixed ordinary common-neighbor graph."""
from collections import Counter
from itertools import combinations
from pathlib import Path
from threading import Timer
import argparse
import gzip
import json
import runpy

HERE=Path(__file__).resolve().parent
source=runpy.run_path(str(HERE/'common-five-cycle.py'));one=source['one'];lib=one['lib']
edge=runpy.run_path(str(HERE/'edge-common-spectrum.py'))
labels=runpy.run_path(str(HERE/'edge-codegree-nine.py'))['edge_labels']


def degrees(g):
    m=len(g);base=m+1;fresh=30-3*m
    for a in range(base,11):
        for b in range(base,a+1):
            residual=fresh-2*(a+b-2*base)
            if residual<0:continue
            if edge['matching_cover'](g,residual):yield a,b


def prepare(g,a,b,reveal=True,marks=(),groups=None):
    m=len(g);st=lib['lib']['State'](33)
    st.block((0,1,2),1)
    for i in range(m):
        st.block((0,3+i,3+m+i),1);st.block((1,3+i,3+2*m+i),1)
    if reveal:
        for x,y in combinations(range(m),2):st.paint(3+x,3+y,g[x]>>y&1)
    first=3+3*m
    boundary=first
    for root,d in enumerate((a,b)):
        stop=boundary+2*(d-m-1)
        for i in range(boundary,stop,2):st.block((root,i,i+1),1)
        for v in range(first,33):
            if v<boundary or v>=stop:st.paint(root,v,0)
        boundary=stop
    groups=groups if groups is not None else [[pair] for pair in marks]
    for j,group in enumerate(groups):
        for x,y in group:st.block((3+x,3+y,boundary+j),1)
    ds=[(a,a),(b,b)]+[(6,10)]*31
    st.propagate(ds);lib['support'](st,ds,lib['lib']['Impossible'])
    return st,ds


def solve(a):
    rows=json.loads((HERE/'common-edge-graphs.json').read_text())
    seen={}
    if a.book.exists():
        with gzip.open(a.book,'rt') as f:
            for i,r,s,g,t in map(json.loads,f):assert g==rows[i][0] and (i,r,s) not in seen;seen[i,r,s]=t
    checked=set();stats=Counter()
    absent=runpy.run_path(str(HERE/'common-eight-absence.py')) if a.without else None
    target=set(json.loads(a.id_file.read_text())[','.join(map(str,a.degrees))]['open']) if a.id_file else None
    for i,(graph,e,t) in enumerate(rows):
        if len(graph)!=a.points or i%a.slice[1]!=a.slice[0] or not a.start<=i<a.stop:continue
        if a.ids and i not in a.ids:continue
        if target is not None and i not in target:continue
        if a.except_ids and i in a.except_ids:continue
        if t<a.triangles or a.ratio and t*a.ratio[1]<e*a.ratio[0]:continue
        for r,s in degrees(tuple(graph)):
            if a.degrees and tuple(a.degrees)!=(r,s):continue
            if a.maxwise and s>=9 and any((graph[x]&graph[y]).bit_count()>1
                                         for x,y in combinations(range(len(graph)),2) if graph[x]>>y&1):continue
            key=i,r,s;stats['cases']+=1;checked.add(key)
            if a.replay_present and key not in seen:continue
            if a.count or key in seen and not a.replay:continue
            try:st,ds=prepare(graph,r,s,marks=labels(graph)[0] if a.anchor else ())
            except lib['lib']['Impossible'] as exc:
                trace='propagation: '+str(exc)
                if a.replay:assert trace==seen[key]
            else:
                f,matrix,_=lib['host']['solve'](st,ds,'glucose4',0,compile_only=True,neighborhoods=not a.maxwise,
                    tight_four=True,maximum_codegree=a.points+1 if a.maxwise else 9,
                    codegree_roots=0 if a.maxwise else 3+a.points,clique_cuts=True,seven_cap=True,
                    maximal_links=4 if a.maxwise else None,density_roots=2 if a.maxwise else 0,
                    profiles=absent['data'](a.without) if absent else None,profile_roots=2 if absent else 3,
                    profile_callback=absent['impose'](a.without) if absent else None)
                if a.hits:runpy.run_path(str(HERE/'common-eight-spokes.py'))['add'](st,ds,matrix,f,a.hits)
                if a.replay:one['checks']['check'](f,seen[key]);continue
                with one['checks']['Solver'](name='glucose4',bootstrap_with=f,with_proof=True) as solver:
                    timer=Timer(a.seconds,solver.interrupt);timer.start();solver.conf_budget(a.budget)
                    try:status=solver.solve_limited(expect_interrupt=True)
                    finally:timer.cancel();timer.join()
                    if status is not False:
                        print(*key,'budget' if status is None else 'SAT',flush=True);continue
                    trace=[]
                    for line in solver.get_proof() or []:
                        if not line.startswith('d '):trace.append(line)
                        if line=='0':break
                    if not trace or trace[-1]!='0':trace.append('0')
                one['checks']['check'](f,trace)
            if not a.replay:
                with gzip.open(a.book,'at') as f:f.write(json.dumps([*key,graph,trace],separators=(',',':'))+'\n')
            stats['checked']+=1
    if a.replay:assert set(seen)<=checked if a.replay_present else set(seen)==checked
    print(dict(stats),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('points',type=int,choices=(7,8));p.add_argument('book',type=Path)
    p.add_argument('--count',action='store_true');p.add_argument('--replay',action='store_true')
    p.add_argument('--replay-present',action='store_true',help='replay the archived subset of a partial search')
    p.add_argument('--slice',type=int,nargs=2,default=(0,1));p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=10000);p.add_argument('--ratio',type=int,nargs=2);p.add_argument('--triangles',type=int,default=0)
    p.add_argument('--anchor',action='store_true');p.add_argument('--degrees',type=int,nargs=2)
    p.add_argument('--except-ids',type=int,nargs='+')
    p.add_argument('--ids',type=int,nargs='+')
    p.add_argument('--maxwise',action='store_true')
    p.add_argument('--id-file',type=Path)
    p.add_argument('--without',choices=('88','89'))
    p.add_argument('--hits',type=int)
    p.add_argument('--seconds',type=int,default=30);p.add_argument('--budget',type=int,default=12000)
    args=p.parse_args();args.replay|=args.replay_present;solve(args)
