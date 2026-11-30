"""Classify an eight-pair side with precisely one missing matching edge."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import argparse
import json
import runpy

HERE=Path(__file__).resolve().parent
perfect=runpy.run_path(str(HERE/'maximum-eight-perfect-side.py'))
edge=perfect['local']['edge'];side=runpy.run_path(str(HERE/'perfect-side-extension33.py'))['side']
zero=runpy.run_path(str(HERE/'neighborhood-zero-blocks.py'))


def blue_packing(H):
    edges={e:1<<j for j,e in enumerate((e for e in combinations(range(16),2) if not H[e[0]]>>e[1]&1))}
    items=[]
    for t in combinations(range(16),3):
        pairs=list(combinations(t,2))
        if all(e in edges for e in pairs) and not any(all(tuple(sorted((x,v))) in edges for v in t)
                for x in range(16) if x not in t):
            items.append(sum(edges[e] for e in pairs))
    return zero['optimum'](items)


def generate(snapshot,pops):
    catalog=json.loads((HERE/'common-edge-graphs.json').read_text())
    orbits=json.loads((HERE/'neighborhood-orbits-31.json').read_text())['8']
    atlas={tuple(g):i for i,(g,_,_) in enumerate(catalog) if len(g)==7}
    open_low={int(k.split(',')[0]):set(v['open']) for k,v in snapshot.items() if k in ('8,8','9,8')}
    open_low[10]={i for g,i in atlas.items() if (10,8) in perfect['local']['degrees'](g)}
    populations=set()
    for N in pops:
        ds=tuple(N.get(str(i),0) for i in range(6,11));populations.update((ds,ds[::-1]))
    answer={}
    for m,multiplicity in orbits:
        full=[row>>1 for row in side(m)[1:]]
        for u,v in combinations(range(16),2):
            if u//2==v//2 or not full[u]>>v&1:continue
            H=full.copy();H[u]^=1<<v;H[v]^=1<<u
            opts=[]
            for i,nb in enumerate(H):
                if i in (u,v):opts.append([7,8,9,10]);continue
                other=[j for j in range(16) if i//2!=j//2 and nb>>j&1]
                assert len(other)==7
                g=edge['canonical'](edge['induced'](tuple(H),other));idx=atlas.get(g,-1)
                degrees=[d for d,ids in open_low.items() if idx in ids]
                if not degrees:break
                opts.append(degrees)
            if len(opts)!=16 or sum(ds==[10] for ds in opts)>4:continue
            cap=blue_packing(H)
            counts={(0,0,0,0)}
            for ds in opts:counts={tuple(a+int(d==i) for i,a in zip(range(7,11),x)) for x in counts for d in ds}
            rootcases=[]
            for N in sorted(populations):
                if not N[2]:continue
                D=sum((i-8)*n for i,n in zip(range(6,11),N))
                for c in counts:
                    if any(n<(i==8)+r for i,n,r in zip(range(6,11),N,(0,*c))):continue
                    h=9-c[0]+c[2]+2*c[3]-D//3
                    if 0<=h<=cap:rootcases.append((N,c,h))
            if rootcases:
                answer[f'{m}/{u}/{v}']=[opts,cap,len(rootcases),min(x[2] for x in rootcases),max(x[2] for x in rootcases)]
    return answer


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--replay',action='store_true');a=p.parse_args()
    pop=json.loads((HERE/'maximum-eight-high-profit33.json').read_text())['signedProfiles']
    answer=generate(json.loads(a.input.read_text()),pop)
    if a.replay:assert answer==json.loads(a.out.read_text())
    else:a.out.write_text(json.dumps(answer,separators=(',',':'))+'\n')
    print(len(answer),'labeled choices',Counter(m.split('/')[0] for m in answer))
