"""Three possible identifications of the red mates of a seven-set inducing K7 minus two disjoint edges."""
from itertools import combinations
from pathlib import Path
from threading import Timer
import argparse
import gzip
import json
import runpy

HERE=Path(__file__).resolve().parent
lib=runpy.run_path(str(HERE/'rooted-core-orders.py'))
checks=runpy.run_path(str(HERE/'six-clique-proofbook.py'))


def instance(n,coincidences):
    st=lib['lib']['State'](n)
    misses={(3,4),(5,6)}
    red=[p for p in combinations(range(7),2) if p not in misses]
    for a,b in misses:st.paint(a,b,0)
    names={}
    different=[((3,5),(4,6)),((3,6),(4,5))]
    for p in red:
        equal=next((u for u,v in different[:coincidences] if p==v),None)
        names[p]=names[equal] if equal else 7+len(set(names.values()))
        st.block((*p,names[p]),1)
    assert len(set(names.values()))==19-coincidences
    return st


def build(c,mode):
    st=instance(33,c)
    bounds=[(6,9)]*7+[(6,10)]*26
    if mode in ('rim','rim66'):
        assert c<2
        bounds[3:7]=[(7,7)]*4
        if mode=='rim66':bounds[:2]=[(6,6)]*2;bounds[7:]=[(6,9)]*26
    elif mode!='all':
        lo=[int(v) for v in mode]
        assert len(lo)<=3 and all(v in (6,7,8,9) for v in lo)
        bounds[:len(lo)]=[(d,d) for d in lo]
        if lo.count(6)>=2:bounds[7:]=[(6,9)]*26
    st.propagate(bounds);lib['support'](st,bounds,lib['lib']['Impossible'])
    f,m,_=lib['host']['solve'](st,bounds,'glucose4',0,compile_only=True,neighborhoods=True,
        clique_cuts=True,tight_four=True,maximum_codegree=9,codegree_roots=7)
    if mode in ('rim','rim66'):rim_clauses(st,m,f,c)
    return f


def rim_clauses(st,m,f,c):
    for a,b in ((3,4),(5,6)):
        inside=set(range(7))-{a,b}
        marked={next(iter(set(t)-inside)) for t,color in st.blocks.items() if color and len(set(t)&inside)==2}
        assert len(marked)==9
        for v in set(range(33))-{a,b}-marked:
            f.append([m[a][v],m[b][v]])
        for z in range(26-c,33):
            for u in (0,1,2):f.append([-m[a][z],-m[b][z],-m[u][z]])


def run(args):
    records={}
    if args.book.exists():
        with gzip.open(args.book,'rt') as fp:
            for mode,c,trace in map(json.loads,fp):
                assert (mode,c) not in records
                records[mode,c]=trace
    for c in args.c:
        key=args.mode,c
        if key in records and not args.replay:continue
        try:cnf=build(c,args.mode)
        except lib['lib']['Impossible'] as e:
            trace='propagation: '+str(e)
            if args.replay:assert records[key]==trace
        else:
            if args.replay:
                checks['check'](cnf,records[key]);print(key,'replayed',len(records[key]),flush=True);continue
            with checks['Solver'](name='glucose4',bootstrap_with=cnf,with_proof=True) as solver:
                timer=Timer(args.seconds,solver.interrupt);timer.start();solver.conf_budget(args.budget)
                try:status=solver.solve_limited(expect_interrupt=True)
                finally:timer.cancel();timer.join()
                if status is not False:
                    print(key, 'SAT' if status else 'budget',flush=True);continue
                trace=[]
                for line in solver.get_proof() or []:
                    if not line.startswith('d '):trace.append(line)
                    if line=='0':break
                if not trace or trace[-1]!='0':trace.append('0')
            checks['check'](cnf,trace)
        print(key,trace if isinstance(trace,str) else len(trace),flush=True)
        if not args.replay:
            with gzip.open(args.book,'at',encoding='ascii') as fp:fp.write(json.dumps([*key,trace],separators=(',',':'))+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode');p.add_argument('book',type=Path);p.add_argument('--c',type=int,nargs='+',default=[0,1,2])
    p.add_argument('--budget',type=int,default=40000);p.add_argument('--seconds',type=int,default=80)
    p.add_argument('--replay',action='store_true');run(p.parse_args())
