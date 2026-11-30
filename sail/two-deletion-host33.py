"""Refute normalized marked sides with two matching defects at a saturated neighbor."""
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
import argparse
import gzip
import json
import runpy
from threading import Timer

HERE=Path(__file__).resolve().parent
first=runpy.run_path(str(HERE/'one-deletion-host33.py'))
iso=first['iso'];side=first['side'];checker=first['checker'];lib=first['lib']


def classify(data):
    groups=defaultdict(list);reps=[];members={}
    for key,(opts,cap) in data.items():
        m,u,v,w,y=map(int,key.split('/'))
        H=[g>>1 for g in side(m)[1:]]
        for a,b in ((u,v),(w,y)):H[a]^=1<<b;H[b]^=1<<a
        colors=[(type0,d) for type0,d in zip(iso['colors'](H),opts)]
        bucket=groups[tuple(sorted(colors))]
        for i,oldH,oldcolors in bucket:
            perm=iso['isomorphism'](H,oldH,colors,oldcolors)
            if perm is not None:
                assert all(perm[j^1]==(perm[j]^1) and opts[j]==reps[i][1][perm[j]] for j in range(16))
                assert all((H[j]>>k&1)==(oldH[perm[j]]>>perm[k]&1) for j,k in combinations(range(16),2))
                break
        else:
            i=len(reps);perm=list(range(16));bucket.append((i,H,colors))
            saturated=[j for j in range(16) if H[j].bit_count()==8]
            root=min(saturated,key=lambda j:(opts[j].bit_count(),bool(opts[j]>>9&1),-colors[j][0][0]))
            reps.append([H,opts,root])
        members[key]=[i,perm]
    return {'representatives':reps,'members':members}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('catalog',type=Path)
    p.add_argument('--generate',action='store_true');p.add_argument('--replay-catalog',action='store_true')
    p.add_argument('--proofs',type=Path);p.add_argument('--replay',action='store_true')
    p.add_argument('--replay-present',action='store_true');p.add_argument('--seconds',type=int,default=45)
    p.add_argument('--slice',type=int,nargs=2,default=(0,1));a=p.parse_args()
    if a.generate or a.replay_catalog:
        result=classify(json.loads((HERE/'two-deletion-signatures33.json').read_text())['candidates'])
        if a.generate:a.catalog.write_text(json.dumps(result,separators=(',',':'))+'\n')
        else:assert json.loads(a.catalog.read_text())==result
    else:result=json.loads(a.catalog.read_text())
    reps=result['representatives']
    cases=[(i,d) for i,(H,opts,j) in enumerate(reps) for d in (8,9,10) if opts[j]>>d&1]
    print('unrooted',len(reps),'root-degree branches',len(cases),flush=True)
    if a.proofs is None:raise SystemExit
    book={};wanted=set()
    if a.proofs.exists():
        with gzip.open(a.proofs,'rt') as stream:
            for i,d,tr in map(json.loads,stream):assert (i,d) not in book;book[i,d]=tr
    for k,(i,d) in enumerate(cases):
        if k%a.slice[1]!=a.slice[0]:continue
        wanted.add((i,d))
        if a.replay_present and (i,d) not in book:continue
        if not (a.replay or a.replay_present) and (i,d) in book:continue
        H,words,root=reps[i];opts=[[deg for deg in range(6,11) if mask>>deg&1] for mask in words]
        try:f=first['formula'](H,opts,root,d)
        except lib['lib']['Impossible'] as exc:
            tr=str(exc)
            if a.replay or a.replay_present:assert tr==book[i,d]
        else:
            if a.replay or a.replay_present:checker['check'](f,book[i,d]);continue
            with checker['Solver'](name='glucose4',bootstrap_with=f,with_proof=True) as sat:
                timer=Timer(a.seconds,sat.interrupt);timer.start()
                try:status=sat.solve_limited(expect_interrupt=True)
                finally:timer.cancel();timer.join()
                if status is not False:print(i,d,'unresolved',flush=True);continue
                tr=[]
                for line in sat.get_proof() or []:
                    if not line.startswith('d '):tr.append(line)
                    if line=='0':break
                if not tr or tr[-1]!='0':tr.append('0')
            checker['check'](f,tr)
        if not (a.replay or a.replay_present):
            with gzip.open(a.proofs,'at') as out:out.write(json.dumps([i,d,tr],separators=(',',':'))+'\n')
        print(i,d,'propagation' if isinstance(tr,str) else len(tr),flush=True)
    if a.replay:assert set(book)==wanted
    if a.replay_present:assert set(book)<=wanted
