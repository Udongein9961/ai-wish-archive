"""Exclude a five-cycle inside the same-color common neighbors of a triangle."""
from itertools import combinations,combinations_with_replacement,permutations
from pathlib import Path
import argparse
import gzip
import json
import runpy

HERE=Path(__file__).resolve().parent
one=runpy.run_path(str(HERE/'seven-nineteen.py'))
matcher=runpy.run_path(str(HERE/'diamond-root-matchings.py'))


def instance(n,c):
    st=one['lib']['lib']['State'](n)
    rim=[tuple(sorted((3+i,3+(i+1)%5))) for i in range(5)]
    for p in combinations(range(3,8),2):
        if p not in rim:st.paint(*p,0)
    pairs=[p for p in combinations(range(8),2) if p[0]<3]+rim
    assert len(pairs)==23
    mates={}
    for p in pairs:
        eq=next((a for a,b in ((rim[0],rim[2]),(rim[1],rim[3]))[:c] if p==b),None)
        mates[p]=mates[eq] if eq else 8+len(set(mates.values()))
        st.block((*p,mates[p]),1)
    assert len(set(mates.values()))==23-c
    return st


def cases(n,c):
    free=n-31+c
    for sig in combinations_with_replacement(range(8),free):
        if 7 in sig:continue   # The five rim vertices already fill the common neighborhood.
        wt=tuple(sum(m>>i&1 for m in sig) for i in range(3))
        if any(a%2 for a in wt) or not wt[0]>=wt[1]>=wt[2]:continue
        if any(sum(m>>i&m>>j&1 for m in sig)>(0 if n==31 else min(wt[i],wt[j])//2) for i,j in combinations(range(3),2)):continue
        if any(tuple(sorted(sum((m>>i&1)<<p[i] for i in range(3)) for m in sig))<sig for p in permutations(range(3))
               if all(wt[i]==wt[p[i]] for i in range(3))):continue
        for g in matcher['graphs'](sig,(0,1,2)):yield sig,tuple(7+i//2 for i in wt),g


def preparation(n,c,key):
    st=instance(n,c);sig,degrees,graph=key;start=31-c
    for v,m in enumerate(sig,start):
        for i in range(3):st.paint(i,v,m>>i&1)
    for i,v,w in graph:st.block((i,start+v,start+w),1)
    bounds=[(d,d) for d in degrees]+[(5 if n==31 else 6,10)]*(n-3)
    st.propagate(bounds);one['lib']['support'](st,bounds,one['lib']['lib']['Impossible'])
    return st,bounds


def formula(n,c,key,mate=None):
    st,bounds=preparation(n,c,key)
    if mate is not None:
        st.block((3,5,mate),0)
        st.propagate(bounds);one['lib']['support'](st,bounds,one['lib']['lib']['Impossible'])
    return one['lib']['host']['solve'](st,bounds,'glucose4',0,compile_only=True,neighborhoods=True,
        clique_cuts=True,tight_four=(n==33),maximum_codegree=(7 if n==31 else 9),codegree_roots=8)[0]


def run(n,c,book,replay,split=None):
    records={}
    if book.exists():
        with gzip.open(book,'rt') as fp:
            for v,k,i,tr in map(json.loads,fp):
                assert (v,k)==(n,c) and i not in records
                records[i]=tr
    catalog=list(cases(n,c));print(n,c,len(catalog),'matched signatures',flush=True)
    jobs=[(i,k,None) for i,k in enumerate(catalog)] if split is None else [
        (f'{split}/{z}',catalog[split],z) for z in one['lib']['lib']['bits'](
            preparation(n,c,catalog[split])[0].candidates(3,5,0))]
    for i,k,mate in jobs:
        if i in records and not replay:continue
        try:f=formula(n,c,k,mate)
        except one['lib']['lib']['Impossible'] as e:
            tr='propagation: '+str(e)
            if replay:assert records[i]==tr
        else:
            if replay:one['checks']['check'](f,records[i]);continue
            with one['checks']['Solver'](name='glucose4',bootstrap_with=f,with_proof=True) as solver:
                solver.conf_budget(100000);result=solver.solve_limited()
                if result is not False:print(i,'SAT' if result else 'budget',flush=True);continue
                tr=[]
                for line in solver.get_proof() or []:
                    if not line.startswith('d '):tr.append(line)
                    if line=='0':break
                if not tr or tr[-1]!='0':tr.append('0')
            one['checks']['check'](f,tr)
        if not replay:
            with gzip.open(book,'at') as fp:fp.write(json.dumps([n,c,i,tr],separators=(',',':'))+'\n')
        print(i,tr if isinstance(tr,str) else len(tr),flush=True)
    if replay:assert len(records)==len(jobs)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('order',type=int,choices=(31,33))
    p.add_argument('coincidences',type=int,choices=range(3));p.add_argument('book',type=Path);p.add_argument('--replay',action='store_true')
    p.add_argument('--split',type=int)
    a=p.parse_args();run(a.order,a.coincidences,a.book,a.replay,a.split)
