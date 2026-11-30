"""Enumerate all accepted local deletion graphs up to the automorphisms of their signed side."""
from itertools import combinations
from pathlib import Path
import argparse
import gzip
import json
import runpy
from threading import Timer

HERE=Path(__file__).resolve().parent
proj=runpy.run_path(str(HERE/'balanced-profit33.py'))
sym=runpy.run_path(str(HERE/'three-defect-compact33.py'))
check=proj['check']


def inventory(mask,deletions):
    orig=sorted(deletions);idx={e:i for i,e in enumerate(orig)}
    return orig,[tuple(idx[tuple(sorted((p[u],p[v])))] for u,v in orig) for p in sym['automorphisms'](mask)]


def orbit(word,perms):
    pts=[i for i in range(56) if word>>i&1]
    return sorted({sum(1<<pi[i] for i in pts) for pi in perms})


def exclusions(words,variables):
    return [[-v if w>>j&1 else v for j,v in enumerate(variables)] for w in words]


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('profit',type=int)
    p.add_argument('mask',type=int);p.add_argument('out',type=Path);p.add_argument('--replay',action='store_true')
    p.add_argument('--limit',type=int,default=500);p.add_argument('--seconds',type=int,default=100)
    p.add_argument('--geometric',action='store_true')
    p.add_argument('--types',type=Path,default=HERE/'balanced-profit-types33.json')
    p.add_argument('--leaf-support',nargs=3,metavar=('POPULATIONS','CAP','MINIMUM'))
    a=p.parse_args();caps=json.loads((HERE/'neighborhood-zero-blocks.json').read_text())['8']
    types=json.loads(a.types.read_text());meta={}
    f=proj['formula'](a.mask,a.profit,types,proj['graph_lookup'](),caps,meta)
    edges,perms=inventory(a.mask,meta['delete']);variables=[meta['delete'][e] for e in edges]
    saved={'profit':a.profit,'mask':a.mask,'orbits':[],'proof':None}
    if a.types.name!='balanced-profit-types33.json':saved['types']=a.types.name
    if a.geometric:saved.update(geometric=True,separations=[])
    if a.leaf_support:saved.update(leafSupport=a.leaf_support,leafExclusions=[])
    if a.out.exists():
        with gzip.open(a.out,'rt') as stream:saved=json.load(stream)
        assert (saved['profit'],saved['mask'])==(a.profit,a.mask) and bool(saved.get('geometric'))==a.geometric
        assert saved.get('types','balanced-profit-types33.json')==a.types.name
        assert saved.get('leafSupport')==a.leaf_support
    covered=set();extra=[]
    for rep,size in saved['orbits']:
        current=orbit(rep,perms);assert rep==current[0] and len(current)==size and not covered.intersection(current)
        covered.update(current);extra.extend(exclusions(current,variables))
    geometry=set()
    if a.geometric:
        full=[r>>1 for r in sym['side'](a.mask)[1:]]
        separator=runpy.run_path(str(HERE/'profit-local-cuts33.py'))['clauses']
        def geometric_rows(word,deg):
            assignment={v if word>>i&1 else -v for i,v in enumerate(variables)}
            assignment.update(v if d==r else -v for flags,r in zip(meta['degrees'],deg) for d,v in enumerate(flags,6))
            return set(separator(full,meta,assignment))
        for word,deg in saved['separations']:
            separated=geometric_rows(word,deg)-geometry;assert separated;geometry.update(separated)
    leaf_clauses=set()
    if a.leaf_support:
        assert a.geometric
        leaf_test=runpy.run_path(str(HERE/'profit-leaf-support33.py'))
        popname,cap,min_gap=a.leaf_support;cap=int(cap);min_gap=int(min_gap)
        aut=sym['automorphisms'](a.mask)
        def feasible(word,deg):
            H=full.copy()
            for k,(u,v) in enumerate(edges):
                if word>>k&1:H[u]^=1<<v;H[v]^=1<<u
            upper=sym['previous']['blue_packing'](H)
            return leaf_test['supported'](H,deg,word.bit_count(),a.profit,upper,popname,cap,min_gap)
        def blocked(word,deg):
            result=set()
            indices=[i for i in range(56) if word>>i&1]
            for pi,points in zip(perms,aut):
                w=sum(1<<pi[i] for i in indices)
                inside=[-meta['degrees'][points[i]][d-6] for i,d in enumerate(deg)]
                result.add(tuple(exclusions([w],variables)[0]+sorted(inside)))
            return result
        for word,deg in saved['leafExclusions']:
            assert not feasible(word,deg)
            added=blocked(word,deg)-leaf_clauses;assert added;leaf_clauses.update(added)
    def base_formula():
        return f+[list(row) for row in sorted(geometry)]+[list(row) for row in sorted(leaf_clauses)]+extra
    if a.replay:
        assert saved['proof'] is not None;check['check'](base_formula(),saved['proof'])
        print(a.mask,len(saved['orbits']),len(covered),len(saved['proof']),flush=True);raise SystemExit
    if saved['proof'] is not None:raise SystemExit
    def write():
        with gzip.open(a.out,'wt') as out:json.dump(saved,out,separators=(',',':'))
    with proj['pack']['Solver'](name='cadical195',bootstrap_with=base_formula()) as solver:
        while len(saved['orbits'])<a.limit:
            solver.conf_budget(55000);ok=solver.solve_limited()
            if ok is not True:break
            assignment=set(solver.get_model());word=sum(1<<i for i,v in enumerate(variables) if v in assignment)
            if a.geometric:
                deg=[next(d for d,v in enumerate(flags,6) if v in assignment) for flags in meta['degrees']]
                added=geometric_rows(word,deg)-geometry
                if added:
                    for row in sorted(added):solver.add_clause(row)
                    saved['separations'].append([word,deg]);geometry.update(added)
                    if len(saved['separations'])%10==0:write()
                    continue
                if a.leaf_support and not feasible(word,deg):
                    added=blocked(word,deg)-leaf_clauses;assert added;leaf_clauses.update(added)
                    for row in sorted(added):solver.add_clause(row)
                    saved['leafExclusions'].append([word,deg])
                    if len(saved['leafExclusions'])%20==0:write()
                    continue
            current=orbit(word,perms);assert not covered.intersection(current);covered.update(current)
            saved['orbits'].append([current[0],len(current)])
            clauses=exclusions(current,variables);extra.extend(clauses)
            for clause in clauses:solver.add_clause(clause)
            if len(saved['orbits'])%10==0:write();print('orbits',len(saved['orbits']),flush=True)
        else:ok=None
    write()
    if ok is False:
        ff=base_formula()
        with proj['pack']['Solver'](name='glucose4',bootstrap_with=ff,with_proof=True) as solver:
            timer=Timer(a.seconds,solver.interrupt);timer.start()
            try:status=solver.solve_limited(expect_interrupt=True)
            finally:timer.cancel();timer.join()
            if status is False:
                tr=[]
                for line in solver.get_proof() or []:
                    if not line.startswith('d '):tr.append(line)
                    if line=='0':break
                if not tr or tr[-1]!='0':tr.append('0')
                check['check'](ff,tr);saved['proof']=tr;write()
    print(a.mask,len(saved['orbits']),len(covered),'complete',saved['proof'] is not None,flush=True)
