"""Apply all saturated spoke graphs simultaneously after two matching-edge deletions."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import argparse
import json
import runpy

HERE=Path(__file__).resolve().parent
previous=runpy.run_path(str(HERE/'maximum-eight-one-deletion.py'))
edge=previous['edge'];perfect=previous['perfect']


def generate(snapshot):
    catalog=json.loads((HERE/'common-edge-graphs.json').read_text())
    orbits=json.loads((HERE/'neighborhood-orbits-31.json').read_text())['8']
    atlas={tuple(g):i for i,(g,_,_) in enumerate(catalog) if len(g)==7}
    allowed=[set(snapshot['8,8']['open']),set(snapshot['9,8']['open']),
             {i for g,i in atlas.items() if (10,8) in perfect['local']['degrees'](g)}]
    pairs=list(combinations(range(7),2))
    @lru_cache(None)
    def options(mask):
        rows=[0]*7
        for k,(i,j) in enumerate(pairs):
            if mask>>k&1:rows[i]|=1<<j;rows[j]|=1<<i
        idx=atlas.get(edge['canonical'](tuple(rows)),-1)
        return sum(1<<d for d,ok in zip((8,9,10),allowed) if idx in ok)
    pop=json.loads((HERE/'maximum-eight-perfect-cut33.json').read_text())['signedProfiles'];Ns=set()
    for N in pop:
        row=tuple(N.get(str(i),0) for i in range(6,11));Ns.update((row,row[::-1]))
    @lru_cache(None)
    def permitted(signature,H):
        hists={(0,0,0,0,0)}
        for value in signature:
            buf=set()
            for d in range(6,11):
                if not value>>d&1:continue
                for h in hists:
                    h1=list(h);h1[d-6]+=1;buf.add(tuple(h1))
            hists=buf
        for hi in hists:
            A=sum((d-8)*v for d,v in zip(range(6,11),hi))
            for N in Ns:
                if any(v+(d==8)>n for d,v,n in zip(range(6,11),hi,N)):continue
                D=sum((d-8)*v for d,v in zip(range(6,11),N))
                if 0<=10+A-D//3<=H:return True
        return False
    answer={};stats=Counter()
    for m,multiplicity in orbits:
        full=[v>>1 for v in previous['side'](m)[1:]]
        crossing=[e for e in combinations(range(16),2) if e[0]//2!=e[1]//2 and full[e[0]]>>e[1]&1]
        codes=[];switch=[]
        for i in range(16):
            near=[x for x in range(16) if x//2!=i//2 and full[i]>>x&1]
            triples={(near[j],near[k]):1<<z for z,(j,k) in enumerate(pairs)}
            codes.append(sum(bit for (u,v),bit in triples.items() if full[u]>>v&1))
            switch.append([triples.get(e,0) for e in crossing])
        for e,f in combinations(range(56),2):
            u,v=crossing[e];w,y=crossing[f]
            opt=[]
            for i in range(16):
                defect=(i in (u,v))+(i in (w,y))
                if defect:o=sum(1<<d for d in range(8-defect,11))
                else:o=options(codes[i]^switch[i][e]^switch[i][f])
                if not o:break
                opt.append(o)
            if len(opt)!=16 or opt.count(1<<10)>4:continue
            stats['spokes']+=1
            adj=full.copy()
            for a,b in [(u,v),(w,y)]:adj[a]^=1<<b;adj[b]^=1<<a
            H=previous['blue_packing'](adj)
            if not permitted(tuple(sorted(opt)),H):continue
            answer[f'{m}/{u}/{v}/{w}/{y}']=[opt,H]
        if len(answer)//500!=stats['milestone']:
            stats['milestone']=len(answer)//500;print(m,len(answer),flush=True)
    return answer,dict(stats)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('snapshot',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--replay',action='store_true');a=p.parse_args()
    ans,stats=generate(json.loads(a.snapshot.read_text()))
    result={'candidates':ans,'counts':stats}
    if a.replay:assert result==json.loads(a.out.read_text())
    else:a.out.write_text(json.dumps(result,separators=(',',':'))+'\n')
    print(len(ans),Counter(key.split('/')[0] for key in ans),flush=True)
