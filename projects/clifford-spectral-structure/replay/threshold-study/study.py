"""Fixed-threshold transfer from integral input to full signed spectra."""
from pathlib import Path
import json
import sys
from time import perf_counter_ns
from random import Random
import gc
from sources import HERE,sources
sys.path.insert(0,str(HERE.parent/'eight-block-study'))
from model import Sector,TotalSpin,block_diag,cistring,matrix,np,symmetric,vstack
from operators import propose
from common import SupportLookup
from linear import Checks
from coverage import direct,sector_coverage
from bounds import BUDGET,U,induced
from common import full

WIDTH=1e-4
GRID=np.linspace(-WIDTH,WIDTH,33)


def cases():
    for row,path in sources():
        with np.load(path,allow_pickle=False) as z:
            n=row['active_electrons']
            a=(n+row['spin_2S'])//2
            yield row['id'],dict(h=np.ascontiguousarray(z['one_body_integrals']),g=np.ascontiguousarray(z['two_body_integrals']),
                                 a=a,b=n-a,e=z['core_constant'].item())


class Solver:
    def __init__(self,p,mode,*,sector_check=sector_coverage):
        h,g=p['h'],p['g']
        base=matrix(p,h,g)
        slope=matrix(p,h,np.zeros_like(g))
        self.parts=[(base,slope)]
        self.logs=[]
        self.source=0.
        if mode=='dense':
            return
        strings=[cistring.make_strings(range(len(h)),p[k]) for k in ('a','b')]
        if mode=='all-parities':
            from response import spin_parts
            from verify import row_cap
            table=SupportLookup(len(h),*strings)
            bins=table.step(h,g)
            if not bins or max(row_cap(base+t*slope,bins) for t in (-WIDTH,WIDTH))>BUDGET:
                bins=[np.arange(len(base))]
            self.parts=spin_parts(p,base,slope,bins,'csf')
            return
        maps=TotalSpin(len(h),*strings).build(np.arange(len(base)))
        if mode=='spin':
            self.parts=[tuple(symmetric(u@(u@m).T) for m in (base,slope)) for u in maps]
            return
        mask=propose(p,'raw')[3]
        sectors=[]
        ordered=[]
        patterns=[]
        states=(strings[0][:,None]^strings[1]).ravel()
        for u in maps:
            tag=(abs(u)@mask)>0
            assert not np.any(tag & ((abs(u)@(~mask))>0))
            order=np.argsort(tag,kind='stable')
            u=u[order]
            ordered.append(u)
            if mode=='search':
                patterns.append(states[u.indices[u.indptr[:-1]]])
            tag=tag[order].astype(int)
            H,V=[symmetric(u@(u@m).T) for m in (base,slope)]
            parts=[(H[np.ix_(tag==k,tag==k)],V[np.ix_(tag==k,tag==k)]) for k in np.unique(tag)]
            sectors.append(Sector(H,V,parts,tag))
        # Verify the coordinate link to the input determinant matrices over the full interval.
        w=vstack(ordered,format='csr')
        wn=induced(w.toarray())
        gamma=(len(base)+8)*U/(1-(len(base)+8)*U)
        floor=1-induced((w@w.T).toarray()-np.eye(len(base)))-gamma*wn**2
        for scale,m,ds in [(1,base,[s.h for s in sectors]),(WIDTH,slope,[s.slope for s in sectors])]:
            d=block_diag(*ds)
            residual=w@m-(w.T@d).T
            self.source+=scale*(induced(residual)+gamma*wn*(induced(m)+induced(d)))
        self.source=self.source/floor*(1+32*U) if floor>0 else float('inf')
        amplitude=1e-13 if mode=='low' else 1e-10
        self.parts=[]
        if mode=='search':
            tab=SupportLookup(len(h),*strings)
            mass=np.bincount(tab.code,weights=np.abs(np.r_[h.ravel(),g.ravel()]),minlength=tab.code_count)
            candidates=np.argsort(tab.flip@mass,kind='stable')[:4]
        for j,s in enumerate(sectors):
            attempts=[]
            if mode=='search':
                for index in candidates:
                    tag=tab.flip[index,patterns[j]].astype(int)
                    if len(np.unique(tag))<2:
                        continue
                    perm=np.argsort(tag,kind='stable')
                    H=s.h[np.ix_(perm,perm)]
                    V=s.slope[np.ix_(perm,perm)]
                    tag=tag[perm]
                    trial=Sector(H,V,[(H[np.ix_(tag==k,tag==k)],V[np.ix_(tag==k,tag==k)]) for k in (0,1)],tag)
                    if direct(trial,WIDTH)>=BUDGET-self.source:
                        mid=Checks(trial,5e-6,amplitude).interval(0.,0.)['bound']
                        if mid>BUDGET-self.source:
                            attempts.append([int(index+1),'center'])
                            continue
                    result,_=sector_coverage(trial,WIDTH,BUDGET-self.source,amplitude=amplitude)
                    attempts.append([int(index+1),result['route']])
                    if result['route']!='rejected':
                        s=trial
                        break
                else:
                    result=dict(route='rejected',calls=0,nearPairs=0,bound=None)
            else:
                result,_=sector_check(s,WIDTH,BUDGET-self.source,amplitude=amplitude)
            self.logs.append(dict(route=result['route'],calls=result['calls'],pairs=result['nearPairs'],
                                  bound=result['bound'],sizes=[len(a) for a,b in s.parts],attempts=attempts))
            self.parts.extend(s.parts if result['route']!='rejected' else [(s.h,s.slope)])
        if self.source>=BUDGET:
            self.parts=[(base,slope)]
        elif mode not in ('partial','search') and any(r['route']=='rejected' for r in self.logs):
            self.parts=[(s.h,s.slope) for s in sectors]

    def values(self,t,e):
        if abs(t)>WIDTH:
            raise ValueError('outside certified interval')
        return np.sort(np.concatenate([np.linalg.eigvalsh(a+t*b) for a,b in self.parts]))+e


def run():
    import argparse,platform,pyscf,scipy
    parser=argparse.ArgumentParser()
    parser.add_argument('--timing',action='store_true')
    parser.add_argument('--followup',action='store_true')
    args=parser.parse_args()
    timing=args.timing or args.followup
    rows={}
    rng=Random(30172)
    for name,p in cases():
        refs=[full((1+t)*p['h'],p['g'],p['e'],p['a'],p['b']) for t in GRID]
        modes=['low','high'] if not timing else ['low','high','partial','spin','dense']
        if args.followup:
            modes=['high','search','spin','all-parities']
        records=[]
        for rep in range(5 if timing else 1):
            rng.shuffle(modes)
            for mode in modes:
                gc.collect()
                start=perf_counter_ns()
                bank=Solver(p,mode)
                built=perf_counter_ns()
                steps=[]
                err=0.
                for t,ref in zip(GRID,refs,strict=True):
                    tick=perf_counter_ns()
                    w=bank.values(t,p['e'])
                    steps.append((perf_counter_ns()-tick)*1e-6)
                    err=max(err,float(abs(w-ref).max()))
                assert err<BUDGET,(name,mode,err)
                prep=(built-start)*1e-6
                records.append(dict(rep=rep,method=mode,first=prep+steps[0],total=prep+sum(steps),steps=steps,
                                    error=err,source=bank.source,sectors=bank.logs))
        rows[name]=records
        print(name,[(r['method'],[s['route'][0] for s in r['sectors']]) for r in records[:len(modes)]],flush=True)
    data=dict(grid=GRID.tolist(),rows=rows,runtime=[platform.python_version(),np.__version__,scipy.__version__,pyscf.__version__,platform.processor()])
    file='followup.json' if args.followup else ('timing.json' if timing else 'frozen.json')
    (HERE/file).write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')


if __name__=='__main__':
    run()
