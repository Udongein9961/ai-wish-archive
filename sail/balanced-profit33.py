"""Test unrestricted high-profit roots at order 33 with saturated-spoke graph constraints."""
import argparse
import gzip
from itertools import combinations
import json
import os
from pathlib import Path
import runpy
from threading import Timer

os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
HERE=Path(__file__).resolve().parent
model=runpy.run_path(str(HERE/'matching-deficit-census33.py'))
pack=runpy.run_path(str(HERE/'neighborhood-packing.py'))
check=runpy.run_path(str(HERE/'six-clique-proofbook.py'))
from pysat.card import CardEnc,EncType,ITotalizer
from pysat.formula import IDPool


def formula(mask,profit,types,lookup,caps,metadata=None):
    rows=[r for r in types if profit<=r[1]-r[0]<=caps[str(mask)]]
    if not rows:return [[]]
    full=[g>>1 for g in model['side'](mask)[1:]]
    def extend(f,delete,choices,top):
        pool=IDPool(start_from=top+1)
        one=pool.id();f.append([one]);card={}
        def atleast(terms,n,guards=()):
            if n<=0:return
            if n>len(terms):f.append(list(guards));return
            for clause in CardEnc.atleast(lits=list(terms),bound=n,vpool=pool,encoding=EncType.seqcounter).clauses:
                f.append([*guards,*clause])
        def counts(terms):
            terms=tuple(terms)
            if terms not in card:
                with ITotalizer(lits=list(terms),ubound=len(terms)-1,top_id=pool.top) as obj:
                    pool.top=obj.top_id;f.extend(obj.cnf.clauses);card[terms]=tuple(obj.rhs)
            return card[terms]
        def equal_flags(terms,ns):
            pos,neg=counts(terms),counts([-u for u in terms]);out={}
            for n in sorted(set(ns)):
                v=pool.id();out[n]=v
                if n<0 or n>len(terms):f.append([-v]);continue
                if n<len(terms):f.append([-v,-pos[n]])
                if n:f.append([-v,-neg[len(terms)-n]])
            return out
        # The packing variables use lexicographic triples with no forced
        # opposite-color observer, and no two points from one root block.
        triangles=[]
        for t in combinations(range(16),3):
            if len({v//2 for v in t})!=3:continue
            if any(not any(full[w]>>v&1 for v in t) for w in range(16) if w not in t):continue
            triangles.append(t)
        assert len(triangles)==len(choices)
        flags=[[pool.id() for d in range(5)] for u in range(16)]
        seven=list(combinations(range(7),2));nodes={}
        def bdd(values,vs):
            current=np.where(values,one,-one).astype(np.int64)
            for v in vs:
                fresh=[]
                for lo,hi in zip(current[::2].tolist(),current[1::2].tolist()):
                    if lo==hi:fresh.append(lo);continue
                    key=v,lo,hi
                    if key not in nodes:
                        r=pool.id();nodes[key]=r
                        f.extend([[-r,v,lo],[-r,-v,hi],[r,v,-lo],[r,-v,-hi]])
                    fresh.append(nodes[key])
                current=np.array(fresh,dtype=np.int64)
            assert len(current)==1;return int(current[0])
        for u in range(16):
            f.append(flags[u]);f.extend([-v,-w] for v,w in combinations(flags[u],2))
            gaps=[v for e,v in delete.items() if u in e]
            hits=[v for t,v in zip(triangles,choices) if u in t]
            near=[v for v in range(16) if v//2!=u//2 and full[u]>>v&1]
            edges=[(k,delete[tuple(sorted((near[i],near[j])))]) for k,(i,j) in enumerate(seven) if full[near[i]]>>near[j]&1]
            size=1<<len(edges);state=np.arange(size,dtype=np.int32)
            bits=np.zeros(size,dtype=np.int32)
            for m,(k,v) in enumerate(edges):bits|=((1-((state>>m)&1))<<k)
            for d,flag in zip(range(6,11),flags[u]):
                atleast(gaps,8-d,[-flag])
                # Remaining opposite neighbors of u on the side need
                # distinct far-side blue mates.
                atleast([*[-v for v in gaps],*hits],len(gaps)+d-9,[-flag])
                if d>=8:
                    graph_bound=bdd((lookup[bits]&(1<<(d-6)))!=0,[v for k,v in edges])
                    f.append([-flag,*gaps,graph_bound])
        # Pick a simultaneous row with actual deficit, internal blue blocks
        # and five red-degree totals among the sixteen neighbors.
        features=[list(delete.values()),choices,*[[row[i] for row in flags] for i in range(5)]]
        tables=[equal_flags(vals,[r[k] for r in rows]) for k,vals in enumerate(features)]
        alternatives=[]
        for r in rows:
            v=pool.id();alternatives.append(v);f.extend([-v,t[n]] for t,n in zip(tables,r))
        f.append(alternatives)
        if metadata is not None:metadata.update(delete=delete,triples=list(zip(choices,triangles)),degrees=flags)
        return f
    return pack['threshold'](8,mask,14,max(r[0] for r in rows),min(r[1] for r in rows),
        profit,zero_cap=caps[str(mask)],minimum_deficit=min(r[0] for r in rows),tight_profit=True,inspect_packing=extend)


def graph_lookup():
    lookup=model['graph_table'](json.loads((HERE/'common-eight-star-filter3.json').read_text()))
    # A degree-ten endpoint forbids five neighbors spanning nine internal edges.
    # Thus four ordinary neighbors of its maximum pair cannot span five edges.
    catalog=json.loads((HERE/'common-edge-graphs.json').read_text())
    from itertools import permutations
    seven=list(combinations(range(7),2));which={pair:k for k,pair in enumerate(seven)}
    powers=np.array([[1<<which[tuple(sorted((pi[i],pi[j])))] for i,j in seven] for pi in permutations(range(7))],dtype=np.int32)
    for g,_,_ in catalog:
        if len(g)==7 and any((g[u]&g[v]).bit_count()>1 for u,v in seven if g[u]>>v&1):
            images=powers[:,[k for k,(u,v) in enumerate(seven) if g[u]>>v&1]].sum(axis=1,dtype=np.int32)
            lookup[images]&=np.uint8(15)
    return lookup


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('profit',type=int);p.add_argument('book',type=Path)
    p.add_argument('--slice',type=int,nargs=2,default=(0,1));p.add_argument('--seconds',type=int,default=35)
    p.add_argument('--replay',action='store_true');p.add_argument('--replay-present',action='store_true');p.add_argument('--ids',type=int,nargs='+')
    p.add_argument('--witnesses',type=Path)
    p.add_argument('--types',type=Path,default=HERE/'balanced-profit-types33.json')
    a=p.parse_args();caps=json.loads((HERE/'neighborhood-zero-blocks.json').read_text())['8']
    types=json.loads(a.types.read_text());lookup=graph_lookup()
    seen={}
    if a.book.exists():
        with gzip.open(a.book,'rt') as inp:
            for m,tr in map(json.loads,inp):assert m not in seen;seen[m]=tr
    target=set()
    for idx,m in enumerate(sorted(int(k) for k,v in caps.items() if v>=a.profit)):
        if idx%a.slice[1]!=a.slice[0] or a.ids and m not in a.ids:continue
        target.add(m)
        if a.replay_present and m not in seen:continue
        if m in seen and not (a.replay or a.replay_present):continue
        meta={};f=formula(m,a.profit,types,lookup,caps,meta)
        if a.replay or a.replay_present:check['check'](f,seen[m]);continue
        with pack['Solver'](name='glucose4',bootstrap_with=f,with_proof=True) as sat:
            tim=Timer(a.seconds,sat.interrupt);tim.start()
            try:res=sat.solve_limited(expect_interrupt=True)
            finally:tim.cancel();tim.join()
            if res is not False:
                if res and a.witnesses:
                    assignment=set(sat.get_model())
                    deleted=[e for e,v in meta['delete'].items() if v in assignment]
                    blocks=[t for v,t in meta['triples'] if v in assignment]
                    degrees=[next(d for d,v in enumerate(flags,6) if v in assignment) for flags in meta['degrees']]
                    assert len(blocks)-len(deleted)>=a.profit
                    with a.witnesses.open('a') as out:out.write(json.dumps([m,deleted,blocks,degrees],separators=(',',':'))+'\n')
                print(m,'SAT' if res else 'unresolved',flush=True);continue
            tr=[]
            for line in sat.get_proof() or []:
                if not line.startswith('d '):tr.append(line)
                if line=='0':break
            if not tr or tr[-1]!='0':tr.append('0')
        check['check'](f,tr)
        with gzip.open(a.book,'at') as out:out.write(json.dumps([m,tr],separators=(',',':'))+'\n')
        print(m,len(f),len(tr),flush=True)
    if a.replay:assert set(seen)==target
    if a.replay_present:assert set(seen)<=target
