"""Quotient deleted matchings by validated signed pair permutations and test the 17-point graph."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import argparse
import json
import runpy

HERE=Path(__file__).resolve().parent
ctx=runpy.run_path(str(HERE/'two-deletion-signatures33.py'));previous=ctx['previous']
side=previous['side']


@lru_cache(None)
def automorphisms(mask,size=8):
    if size==8:H=[r>>1 for r in side(mask)[1:]]
    else:
        pairs0={pair:1<<i for i,pair in enumerate(combinations(range(1,size),2))}
        H=[1<<(u^1) for u in range(2*size)]
        for i,j in combinations(range(size),2):
            cross=int(bool(mask&pairs0.get((i,j),0)))
            for k in (0,1):u,v=2*i+k,2*j+(k^cross);H[u]|=1<<v;H[v]|=1<<u
    pairs=list(combinations(range(size),2));G=[[0]*size for _ in range(size)]
    for i,j in pairs:G[i][j]=G[j][i]=int(not (H[2*i]>>2*j&1))
    answer=[]
    for order in permutations(range(size)):
        flip=[0]+[G[order[0]][order[i]]^G[0][i] for i in range(1,size)]
        if not all(G[i][j]^flip[i]^flip[j]==G[order[i]][order[j]] for i,j in pairs):continue
        for global_flip in (0,1):
            perm=tuple(2*order[i//2]+(flip[i//2]^global_flip^(i%2)) for i in range(2*size))
            assert all(perm[i^1]==(perm[i]^1) for i in range(2*size))
            assert all((H[u]>>v&1)==(H[perm[u]]>>perm[v]&1) for u,v in combinations(range(2*size),2))
            answer.append(perm)
    return answer


def obstruction(H,opts,center=8):
    order=len(H);allv=(1<<order)-1
    for c,adj in [(1,H),(0,[allv&~(r|1<<i) for i,r in enumerate(H)])]:
        for x,y,z in combinations(range(order),3):
            if not (adj[x]>>y&adj[x]>>z&adj[y]>>z&1):continue
            cloud=adj[x]&adj[y]&adj[z];size=cloud.bit_count()
            if size>5:return c,'cloud',x,y,z
            if size<=2:continue
            vertices=[i for i in range(order) if cloud>>i&1]
            if any((adj[v]&cloud).bit_count()>2 for v in vertices):return c,'four-clique',x,y,z
            unpeeled=cloud
            while unpeeled:
                before=unpeeled
                for v in vertices:
                    if unpeeled>>v&1 and (adj[v]&unpeeled).bit_count()<=1:unpeeled^=1<<v
                if before==unpeeled:return c,'cycle',x,y,z
            for four in combinations(vertices,4):
                if not any(adj[i]>>j&1 for i,j in combinations(four,2)):return c,'independent-four',x,y,z
        for five in combinations(range(order),5):
            s=sum(1<<v for v in five)
            if sum((adj[v]&s).bit_count() for v in five)!=20:continue
            for w in range(order):
                if w in five:continue
                nb=adj[w]&s
                if nb.bit_count()==5:return c,'six-clique',*five,w
                if nb.bit_count()!=4:continue
                universal=[q for q in five if nb>>q&1]
                # On a 14-edge six-set no universal vertex has own degree ten.
                # At most one universal has own degree at least nine.
                own9=0
                for v in universal:
                    word=((1<<(center-6)) if v==0 else opts[v-1])
                    if c:
                        word&=15
                        if not word:return c,'ten-universal',*five,w
                        own9+=not bool(word&7)
                    else:
                        word&=30
                        if not word:return c,'ten-universal',*five,w
                        own9+=not bool(word&28)
                    if v:opts[v-1]=word
                if own9>1:return c,'two-nine',*five,w
    return None


def compress(source):
    raw=source['candidates'];d=source['deficit'];todo=set(raw);groups=[];dig=Counter()
    for key,words in raw.items():
        if key not in todo:continue
        mask,*ends=map(int,key.split('/'));deleted=tuple(zip(ends[::2],ends[1::2]))
        H=side(mask)
        for u,v in deleted:H[1+u]^=1<<(1+v);H[1+v]^=1<<(1+u)
        members=[]
        for gen in automorphisms(mask):
            result=sorted(tuple(sorted((gen[u],gen[v]))) for u,v in deleted)
            other='/'.join(map(str,[mask,*[v for pair in result for v in pair]]))
            if other not in todo:continue
            assert all(words[i]==raw[other][gen[i]] for i in range(16))
            members.append([other,gen]);todo.remove(other)
        assert members
        opts=list(words);reason=obstruction(H,opts)
        if reason:dig[reason[1]]+=len(members)
        else:
            cap=previous['blue_packing']([h>>1 for h in H[1:]])
            A=sum((w&-w).bit_length()-3 for w in opts)
            if 8+d+A-6>cap:reason=('packing',cap);dig['packing']+=len(members)
        groups.append([key,opts,reason,members])
    assert not todo
    return groups,dict(dig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--replay',action='store_true');a=p.parse_args()
    groups,stats=compress(json.loads(a.input.read_text()));result={'orbits':groups,'counts':stats}
    if a.replay:assert json.loads(a.output.read_text())==json.loads(json.dumps(result))
    else:a.output.write_text(json.dumps(result,separators=(',',':'))+'\n')
    print(len(groups),'total orbits',sum(row[2] is None for row in groups),'open orbits',stats,flush=True)
