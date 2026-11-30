"""Impose the excluded adjacent-pair orbits at all five positions of the rim cycle."""
from itertools import combinations,permutations
from pathlib import Path
from threading import Timer
import argparse
import gzip
import json
import runpy

HERE=Path(__file__).resolve().parent
cube=runpy.run_path(str(HERE/'common-cycle-cubes.py'));core=cube['core'];one=cube['one']


def catalog():
    key,first,short=cube['setup'](0,2)
    proven=set()
    for j in (0,1):
        with gzip.open(HERE/f'common-cycle-cubes-0-{j}.jsonl.gz','rt') as f:
            for i,d,k,w,tr in map(json.loads,f):
                assert (i,d)==(0,2) and tuple(w)==short[k]
                proven.add(k)
    hard=[w for j,w in enumerate(short) if j not in proven]
    assert hard==[(8,9),(8,13),(8,24)]
    st,bounds=core['preparation'](33,0,key)
    cycle=(3,5,7,4,6)
    edges=[tuple(sorted((v,cycle[(i+1)%5]))) for i,v in enumerate(cycle)]
    marks={tuple(sorted(x for x in t if x<8)):next(x for x in t if x>=8)
           for t,c in st.blocks.items() if c and sum(x<8 for x in t)==2}
    actions=[];allow={i:set() for i in range(5)}
    for up in permutations(range(3)):
        for direction in (-1,1):
            for shift in range(5):
                p=list(up)+[3+(shift+direction*i)%5 for i in range(5)]+list(range(8,33))
                def img(e):return tuple(sorted(p[x] for x in e))
                for e,z in marks.items():p[z]=marks[img(e)]
                assert all(st.blocks.get(tuple(sorted(p[v] for v in t)))==c for t,c in st.blocks.items())
                assert all(bounds[u]==bounds[p[u]] for u in range(33))
                assert all((st.g[c][x]>>y&1)==(st.g[c][p[x]]>>p[y]&1) for c in (0,1) for x,y in combinations(range(33),2))
                targets=[edges.index(img(e)) for e in edges]
                actions.append((p,targets))
                a,b=targets[:2]
                for x,y in hard:
                    if b==(a+1)%5:allow[a].add((p[x],p[y]))
                    else:assert a==(b+1)%5;allow[b].add((p[y],p[x]))
    complete=set()
    def visit(word):
        if len(word)==5:
            if (word[4],word[0]) not in allow[4]:return
            complete.add(tuple(word));return
        for u,v in allow[len(word)-1]:
            if word[-1]==u:visit(word+[v])
    for u in sorted({u for u,v in allow[0]}):visit([u])
    reps={}
    for word in sorted(complete):
        if word in reps:continue
        for p,targets in actions:
            image=[0]*5
            for i,z in enumerate(word):image[targets[i]]=p[z]
            image=tuple(image);assert image in complete
            reps[image]=word
    selected=sorted(set(reps.values()))
    print('hard pair orbits',len(hard),'complete labeled walks',len(complete),'complete orbits',len(selected),flush=True)
    return key,edges,selected


def run(a):
    key,edges,rows=catalog();seen={}
    if a.book.exists():
        with gzip.open(a.book,'rt') as f:
            for i,w,tr in map(json.loads,f):assert tuple(w)==rows[i];seen[i]=tr
    for i,row in enumerate(rows):
        if i%a.slice[1]!=a.slice[0] or i in seen and not a.replay:continue
        try:f=cube['formula'](key,edges,row)
        except one['lib']['lib']['Impossible'] as exc:
            tr='propagation: '+str(exc)
            if a.replay:assert seen[i]==tr
        else:
            if a.replay:one['checks']['check'](f,seen[i]);continue
            with one['checks']['Solver'](name='glucose4',bootstrap_with=f,with_proof=True) as solver:
                timer=Timer(a.seconds,solver.interrupt);timer.start();solver.conf_budget(a.budget)
                try:status=solver.solve_limited(expect_interrupt=True)
                finally:timer.cancel();timer.join()
                if status is not False:print(i,'SAT' if status else 'budget',flush=True);continue
                tr=[]
                for l in solver.get_proof() or []:
                    if not l.startswith('d '):tr.append(l)
                    if l=='0':break
                if not tr or tr[-1]!='0':tr.append('0')
            one['checks']['check'](f,tr)
        if not a.replay:
            with gzip.open(a.book,'at') as f:f.write(json.dumps([i,row,tr],separators=(',',':'))+'\n')
        print(i,len(tr) if isinstance(tr,list) else tr,flush=True)
    if a.replay:assert set(seen)==set(range(a.slice[0],len(rows),a.slice[1]))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('book',type=Path)
    p.add_argument('--budget',type=int,default=35000);p.add_argument('--seconds',type=int,default=90)
    p.add_argument('--slice',type=int,nargs=2,default=(0,1));p.add_argument('--replay',action='store_true');run(p.parse_args())
