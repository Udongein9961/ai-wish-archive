"""Quotient one-deletion hosts at a degree-eight saturated leaf and replay RUP proofs."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import argparse
import gzip
import json
import runpy
from threading import Timer

HERE=Path(__file__).resolve().parent
perfect=runpy.run_path(str(HERE/'maximum-eight-perfect-host.py'))
side=runpy.run_path(str(HERE/'perfect-side-extension33.py'))['side']
iso=runpy.run_path(str(HERE/'seven-perfect-orbits31.py'))
lib=perfect['lib'];checker=perfect['check']


def representatives(table):
    bases=[];members={}
    for key,(opts,upper,_,lo,hi) in table.items():
        mask,u,v=map(int,key.split('/'))
        H=[g>>1 for g in side(mask)[1:]];H[u]^=1<<v;H[v]^=1<<u
        # H_blue = 9 + A - D/3 and D <= 18. Two degree-seven
        # leaves are possible. Four degree-ten leaves would force H_blue>=9.
        assert upper<=8 and hi<=upper and sum(7 in ds for ds in opts)==2
        eligible=[i for i,ds in enumerate(opts) if ds in ([8],[8,10])]
        assert len(eligible)>=4
        for start in eligible[:4]:
            tags=[(c,tuple(opts[j]),j==start) for j,c in enumerate(iso['colors'](H))]
            for z,(h,oldH,oldtags,labels,oldstart) in enumerate(bases):
                if sorted(tags)!=sorted(oldtags):continue
                perm=iso['isomorphism'](H,oldH,tags,oldtags)
                if perm is not None:
                    assert perm[start]==oldstart and all(perm[i^1]==(perm[i]^1) for i in range(16))
                    assert all((H[i]>>j&1)==(oldH[perm[i]]>>perm[j]&1) for i,j in combinations(range(16),2))
                    break
            else:
                z=len(bases);perm=list(range(16));bases.append((key,H,tags,opts,start))
            members[f'{key}/{start}']=[z,perm]
    return [[key,H,opts,start] for key,H,tags,opts,start in bases],members


def formula(H,opts,root,degree=8):
    st=lib['lib']['State'](33);ds=[(8,8)]+[(min(s),max(s)) for s in opts]+[(6,10)]*16
    assert degree in opts[root] and 8<=degree<=10
    ds[1+root]=(degree,degree)
    for i in range(8):st.block((0,2*i+1,2*i+2),1)
    for v in range(17,33):st.paint(0,v,0)
    for i,j in combinations(range(16),2):
        st.paint(1+i,1+j,H[i]>>j&1)
    nb=[j for j in range(16) if j//2!=root//2 and H[root]>>j&1]
    assert len(nb)==7
    for j,v in enumerate(nb):st.block((1+root,1+v,17+j),1)
    end=24+2*(degree-8)
    for v in range(24,end,2):st.block((1+root,v,v+1),1)
    for v in range(end,33):st.paint(1+root,v,0)
    st.propagate(ds);lib['support'](st,ds,lib['lib']['Impossible'])
    return lib['host']['solve'](st,ds,'glucose4',0,compile_only=True,
        maximum_codegree=8,codegree_roots=0,maximal_links=4,tight_four=True,
        clique_cuts=True,seven_cap=True,density_roots=1)[0]


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('catalog',type=Path)
    p.add_argument('proofs',type=Path);p.add_argument('--seconds',type=int,default=80)
    p.add_argument('--replay',action='store_true');p.add_argument('--slice',type=int,nargs=2,default=(0,1))
    a=p.parse_args();orig=json.loads((HERE/'maximum-eight-one-deletion.json').read_text());bases,members=representatives(orig)
    cover={'representatives':bases,'keys':members}
    if a.catalog.exists():assert json.loads(a.catalog.read_text())==cover
    else:a.catalog.write_text(json.dumps(cover,separators=(',',':'))+'\n')
    print('orbits',len(bases),'rooted members',len(members),flush=True)
    seen={}
    if a.proofs.exists():
        with gzip.open(a.proofs,'rt') as inp:
            for i,tr in map(json.loads,inp):assert i not in seen;seen[i]=tr
    target=set()
    for i,(name,H,opts,start) in enumerate(bases):
        if i%a.slice[1]!=a.slice[0]:continue
        target.add(i)
        if i in seen and not a.replay:continue
        try:f=formula(H,opts,start)
        except lib['lib']['Impossible'] as exc:
            tr=str(exc)
            if a.replay:assert seen[i]==tr
        else:
            if a.replay:checker['check'](f,seen[i]);continue
            with checker['Solver'](name='glucose4',bootstrap_with=f,with_proof=True) as solver:
                tim=Timer(a.seconds,solver.interrupt);tim.start()
                try:res=solver.solve_limited(expect_interrupt=True)
                finally:tim.cancel();tim.join()
                if res is not False:print(i,'unresolved',flush=True);continue
                tr=[]
                for row in solver.get_proof() or []:
                    if not row.startswith('d '):tr.append(row)
                    if row=='0':break
                if not tr or tr[-1]!='0':tr.append('0')
            checker['check'](f,tr)
        if not a.replay:
            with gzip.open(a.proofs,'at') as out:out.write(json.dumps([i,tr],separators=(',',':'))+'\n')
        print(i,'propagation' if isinstance(tr,str) else len(tr),flush=True)
    if a.replay:assert set(seen)==target
