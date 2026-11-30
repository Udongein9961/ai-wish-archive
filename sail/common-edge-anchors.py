"""Share a host CNF among all graphs having an isomorphic set of incompatible marked edges."""
from collections import defaultdict
from contextlib import ExitStack
from itertools import combinations
from pathlib import Path
import argparse
import json
import runpy

HERE=Path(__file__).resolve().parent
lift=runpy.run_path(str(HERE/'common-edge-lifts.py'))
old=runpy.run_path(str(HERE/'edge-codegree-nine.py'))
canonical=lift['edge']['canonical']


def representative(g):
    edges=old['edge_labels'](g)[0]
    m=len(g)
    skeleton=tuple(sum(1<<j for j in range(m) if tuple(sorted((i,j))) in edges) for i in range(m))
    s=canonical(skeleton)
    def label(order,unused):
        i=len(order)
        if i==m:return tuple(order)
        for v in unused:
            if s[i].bit_count()!=skeleton[v].bit_count():continue
            if any((s[i]>>j&1)!=(skeleton[v]>>u&1) for j,u in enumerate(order)):continue
            image=label(order+[v],unused-{v})
            if image is not None:return image
    order=label([],set(range(m)));assert order is not None
    norm=lift['edge']['induced'](g,order)
    assert lift['edge']['induced'](skeleton,order)==s
    return s,norm


def run(z):
    m=z.points
    rows=json.loads((HERE/'common-edge-graphs.json').read_text());groups=defaultdict(list)
    for i,(g,e,t) in enumerate(rows):
        if len(g)!=m or (z.a,z.b) not in lift['degrees'](tuple(g)):continue
        sk,graph=representative(tuple(g));groups[sk].append((i,graph))
    print('groups',len(groups),'graphs',sum(map(len,groups.values())),flush=True)
    pts=list(combinations(range(m),2));result={};verifier=lift['one']['checks'];kit=lift['lib']
    for j,(s,graphs) in enumerate(sorted(groups.items())):
        if j%z.slice[1]!=z.slice[0]:continue
        marks=[p for p in pts if s[p[0]]>>p[1]&1]
        try:st,ds=lift['prepare'](s,z.a,z.b,reveal=False,marks=marks)
        except kit['lib']['Impossible'] as exc:
            result[j]={'rejected':str(exc),'graphs':[i for i,g in graphs]};continue
        f,variables,_=kit['host']['solve'](st,ds,'glucose4',0,compile_only=True,
            maximum_codegree=m+1,codegree_roots=3+m,maximal_links=4,tight_four=True,clique_cuts=True,seven_cap=True)
        unit=[];open_cases=[];fixed=[]
        with ExitStack() as stack:
            sol=stack.enter_context(verifier['Solver'](name='glucose4',bootstrap_with=f))
            if z.replay:checker=stack.enter_context(verifier['Solver'](name='minisat22',bootstrap_with=f))
            for i,g in graphs:
                if any(st.g[1-(g[x]>>y&1)][3+x]>>(3+y)&1 for x,y in pts):
                    fixed.append(i);continue
                assumptions=[(1 if g[x]>>y&1 else -1)*variables[3+x][3+y] for x,y in pts]
                if sol.propagate(assumptions=assumptions)[0]:open_cases.append(i)
                else:
                    unit.append(i)
                    if z.replay:assert not checker.propagate(assumptions=assumptions)[0]
        result[j]={'skeleton':list(s),'clauses':len(f),'fixed':fixed,'unit':unit,'open':open_cases}
        print(j,len(graphs),len(fixed),len(unit),len(open_cases),flush=True)
    value={str(j):data for j,data in result.items()}
    if z.replay:assert value==json.loads(z.book.read_text())
    else:z.book.write_text(json.dumps(value,separators=(',',':'))+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('points',type=int,choices=(7,8))
    p.add_argument('a',type=int);p.add_argument('b',type=int);p.add_argument('book',type=Path)
    p.add_argument('--slice',type=int,nargs=2,default=(0,1));p.add_argument('--replay',action='store_true');run(p.parse_args())
