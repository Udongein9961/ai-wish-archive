"""Vectorized simultaneous seven-neighbor check for small eight-pair deficits."""
import argparse
from functools import lru_cache
from itertools import combinations,permutations
import json
import os
from pathlib import Path
import runpy

os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
HERE=Path(__file__).resolve().parent
ctx=runpy.run_path(str(HERE/'two-deletion-signatures33.py'))
side=ctx['previous']['side']


def graph_table(snapshot):
    edge_pairs=list(combinations(range(7),2));which={p:k for k,p in enumerate(edge_pairs)}
    powers=np.array([[1<<which[tuple(sorted((perm[u],perm[v])))] for u,v in edge_pairs]
                     for perm in permutations(range(7))],dtype=np.int32)
    table=np.zeros(1<<21,dtype=np.uint8)
    allowed=(set(snapshot['8,8']['open']),set(snapshot['9,8']['open']))
    graphs=json.loads((HERE/'common-edge-graphs.json').read_text())
    for i,(g,_,_) in enumerate(graphs):
        if len(g)!=7:continue
        deg=sum(1<<(d-6) for d,ids in zip((8,9),allowed) if i in ids)
        if (10,8) in ctx['perfect']['local']['degrees'](tuple(g)):deg|=16
        if deg:
            mask=powers[:,[k for k,(u,v) in enumerate(edge_pairs) if g[u]>>v&1]].sum(axis=1,dtype=np.int32)
            assert not table[mask].any()
            table[mask]=deg
    return table


def run(deficit,snapshot,table,emit,interval):
    pairs=list(combinations(range(7),2))
    orbits=json.loads((HERE/'neighborhood-orbits-31.json').read_text())['8']
    caps=json.loads((HERE/'neighborhood-zero-blocks.json').read_text())['8']
    all_deletions=np.array(list(combinations(range(56),deficit)),dtype=np.uint8)
    pop=json.loads((HERE/'maximum-eight-two-deficit33.json').read_text())['signedProfiles'];Ns=set()
    for N in pop:
        row=tuple(N.get(str(i),0) for i in range(6,11));Ns.update((row,row[::-1]))
    @lru_cache(None)
    def possible(classes,cap):
        choices={(0,0,0,0,0)}
        for word in classes:
            choices={tuple(v+(i==d) for i,v in enumerate(h)) for d in range(5) if word>>d&1 for h in choices}
        for h in choices:
            A=sum((i-2)*n for i,n in enumerate(h))
            for N in Ns:
                if any(n+(i==2)>v for i,(n,v) in enumerate(zip(h,N))):continue
                D=sum((i-2)*n for i,n in enumerate(N))
                if 0<=8+deficit+A-D//3<=cap:return True
        return False
    result={};totals={}
    for idx,(mask,count) in enumerate(orbits):
        if not interval[0]<=idx<interval[1]:continue
        H=[r>>1 for r in side(mask)[1:]]
        crossing=[e for e in combinations(range(16),2) if e[0]//2!=e[1]//2 and H[e[0]]>>e[1]&1]
        alive=all_deletions;opts=np.empty((len(alive),16),dtype=np.uint8)
        for i in range(16):
            near=[v for v in range(16) if v//2!=i//2 and H[i]>>v&1]
            triple={(near[u],near[v]):1<<k for k,(u,v) in enumerate(pairs)}
            base=sum(bit for (u,v),bit in triple.items() if H[u]>>v&1)
            flip=np.array([triple.get(e,0) for e in crossing],dtype=np.int32)
            incidence=np.array([int(i in e) for e in crossing],dtype=np.uint8)
            m=incidence[alive].sum(axis=1,dtype=np.uint8)
            small=np.bitwise_xor.reduce(flip[alive],axis=1)^base
            options=table[small].copy()
            for d in range(1,deficit+1):options[m==d]=sum(1<<j for j in range(max(0,2-d),5))
            opts[:,i]=options
            keep=options!=0
            if not np.all(keep):alive=alive[keep];opts=opts[keep]
            if len(alive)==0:break
        if not len(alive):continue
        keep=(opts==16).sum(axis=1)<=4
        alive=alive[keep];opts=opts[keep]
        # Every internal blue block using a new edge pays for a distinct deletion;
        # all other eligible triples were already eligible before the deletions.
        cap=caps[str(mask)]+deficit
        keep=[j for j,v in enumerate(opts.tolist()) if possible(tuple(sorted(v)),cap)]
        if not keep:continue
        totals[str(mask)]=len(keep)
        if emit:
            for j in keep:
                ends=[u for k in alive[j] for u in crossing[k]]
                result['/'.join(map(str,[mask,*ends]))]=opts[j].tolist()
    return totals,result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('d',type=int,choices=(2,3,4))
    p.add_argument('snapshot',type=Path);p.add_argument('out',type=Path);p.add_argument('--emit',action='store_true')
    p.add_argument('--replay',action='store_true')
    p.add_argument('--range',type=int,nargs=2,default=(0,243));a=p.parse_args()
    snap=json.loads(a.snapshot.read_text());counts,choices=run(a.d,snap,graph_table(snap),a.emit,a.range)
    out={'deficit':a.d,'input':a.snapshot.name,'interval':list(a.range),'counts':counts}
    if a.emit:out['candidates']=choices
    if a.replay:assert out==json.loads(a.out.read_text())
    else:a.out.write_text(json.dumps(out,separators=(',',':'))+'\n')
    print(a.d,len(counts),'signings',sum(counts.values()),'labeled deletion sets',flush=True)
