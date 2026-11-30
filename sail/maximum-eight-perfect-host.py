"""Refute a simultaneous complete paired side in a maximum-eight STS(33)."""
from itertools import combinations
from pathlib import Path
import argparse
import gzip
import json
import runpy
from threading import Timer

HERE=Path(__file__).resolve().parent
local=runpy.run_path(str(HERE/'common-edge-lifts.py'))
lib=local['lib'];check=local['one']['checks']


def formula(mask,choices,anchored=False):
    st=lib['lib']['State'](33);ds=[(8,8)]+[(6,10)]*32
    for a,(_,degrees) in enumerate(choices):
        x,y=2*a+1,2*a+2
        st.block((0,x,y),1)
        ds[x]=ds[y]=(min(degrees),max(degrees))
    for x in range(17,33):st.paint(0,x,0)
    for a,b in combinations(range(8),2):
        bit=0 if a==0 else mask>>((a-1)*(14-a)//2+b-a-1)&1
        for j in range(2):
            for k in range(2):st.paint(2*a+1+j,2*b+1+k,int((j^k)==bit))
    if anchored:
        assert choices[0][1]==[8,10] and sum(link==choices[0][0] for link,ds0 in choices)>=3
        ds[1]=(8,8)
        neighbors=[u for u in range(3,17) if st.g[1][1]>>u&1]
        assert len(neighbors)==7
        for i,v in enumerate(neighbors):st.block((1,v,17+i),1)
        for v in range(24,33):st.paint(1,v,0)
    st.propagate(ds);lib['support'](st,ds,lib['lib']['Impossible'])
    f,_,_=lib['host']['solve'](st,ds,'glucose4',0,compile_only=True,
        maximum_codegree=8,codegree_roots=0,maximal_links=4,tight_four=True,
        clique_cuts=True,seven_cap=True,density_roots=1)
    return f


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('signatures',type=Path);p.add_argument('proofs',type=Path)
    p.add_argument('--replay',action='store_true');p.add_argument('--seconds',type=int,default=80)
    p.add_argument('--anchored',action='store_true');p.add_argument('--ids',type=int,nargs='+')
    a=p.parse_args();data=json.loads(a.signatures.read_text())['signatures']
    book={}
    if a.proofs.exists():
        with gzip.open(a.proofs,'rt') as inp:
            for mask,trace in map(json.loads,inp):assert mask not in book;book[mask]=trace
    tested=set()
    for key,choices in data.items():
        mask=int(key)
        if a.ids and mask not in a.ids:continue
        if 2*sum(min(ds)==10 for _,ds in choices)>4:continue
        tested.add(mask)
        if mask in book and not a.replay:continue
        try:f=formula(mask,choices,a.anchored)
        except lib['lib']['Impossible'] as exc:
            trace=str(exc)
            if a.replay:assert book[mask]==trace
        else:
            if a.replay:check['check'](f,book[mask]);continue
            with check['Solver'](name='glucose4',bootstrap_with=f,with_proof=True) as solver:
                timer=Timer(a.seconds,solver.interrupt);timer.start()
                try:res=solver.solve_limited(expect_interrupt=True)
                finally:timer.cancel();timer.join()
                if res is not False:print(mask,'unresolved',flush=True);continue
                trace=[]
                for line in solver.get_proof() or []:
                    if not line.startswith('d '):trace.append(line)
                    if line=='0':break
                if not trace or trace[-1]!='0':trace.append('0')
            check['check'](f,trace)
        if not a.replay:
            with gzip.open(a.proofs,'at') as out:out.write(json.dumps([mask,trace],separators=(',',':'))+'\n')
        print(mask,'propagation' if isinstance(trace,str) else len(trace),flush=True)
    if a.replay:assert set(book)==tested
