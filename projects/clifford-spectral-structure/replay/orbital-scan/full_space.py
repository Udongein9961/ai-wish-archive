"""Unprojected 4096-state extension with a sector-native independent full spectrum."""
from inputs import HERE,verify_files,corpus,np
from chemistry import JordanWigner
from spin import Decoder,Dispatch,spin_states,highest
from scipy.sparse import csr_matrix
from validate import SpinSector
from dispatch_test import exact_residual,certified
from limits import Trusted
from fast_direct import FastDirect
from time import perf_counter_ns
import json
import random
import argparse


class AllSectors:
    def __init__(self,m,jw):
        self.blocks=[(SpinSector(m,a,b),1 if a==b else 2) for a in range(m+1) for b in range(a+1)]
        assert sum(rep*sec.N for sec,rep in self.blocks)==4**m
        self.identity=None if jw is None else jw.transform[jw.words.index('I'*(2*m)),1:].toarray().ravel()

    def spectrum(self,v,identity=None):
        if identity is not None:
            v=np.r_[identity-self.identity@v,v]
        out=[]
        for sec,rep in self.blocks:
            vals=sec.eig(v)
            out.extend([vals]*rep)
        return np.sort(abs(np.concatenate(out)))


class HighestSectors:
    def __init__(self,m,base):
        self.identity=base.identity
        self.blocks=[]
        for (a,b),(sec,_) in zip(((a,b) for a in range(m+1) for b in range(a+1)),base.blocks,strict=True):
            q=highest(m,a,b,spin_states(m,a,b))
            qt=None if q.shape==(sec.N,sec.N) and np.array_equal(q,np.eye(sec.N)) else csr_matrix(q.T)
            self.blocks.append((sec,qt,a-b+1))
        assert sum((sec.N if qt is None else qt.shape[0])*mult for sec,qt,mult in self.blocks)==4**m

    def spectrum(self,v,identity=None):
        if identity is not None: v=np.r_[identity-self.identity@v,v]
        out=[]
        for sec,qt,mult in self.blocks:
            h=(sec.map@v).reshape(sec.N,sec.N)
            if qt is not None: h=(qt@(qt@h).T).T
            out.append(np.repeat(np.linalg.eigvalsh(h),mult))
        return np.sort(abs(np.concatenate(out)))


def solve(name,frames,cases,refs,d,k,high,check=False):
    times=[];events=[]
    t0=perf_counter_ns()
    if name=='frozen': solver=FastDirect()
    if name in ('dispatch','spin_dispatch'): solver=Dispatch(d,k if name=='dispatch' else high)
    if name=='spin_trusted': solver=Trusted(d,high)
    for s,p,ref in zip(frames,cases,refs):
        start=perf_counter_ns() if times else t0
        if name=='native': val=k.spectrum(s['full']);event='known';bound=0.
        elif name=='spin_native': val=high.spectrum(s['full']);event='known';bound=0.
        elif name=='spin_trusted': val=solver.step(p);event='known';bound=0.
        elif name in ('dispatch','spin_dispatch'): val,event=solver.step(p);bound=solver.b
        else: val,event,_=solver.step(p);bound=solver.b
        times.append((perf_counter_ns()-start)/1e6)
        if check:
            err=float(abs(val-ref).max()/max(1.,ref[-1]))
            assert err<1e-9
            rec=dict(event=event,bound=bound,relative=err)
            if name in ('dispatch','spin_dispatch'):
                a,b=exact_residual(p,d);certified(a,b,bound)
                rec['exactResidual']=a/b
            if name=='frozen': rec.update(groups=len(solver.groups))
            events.append(rec)
    return times,events


def cold_nitrogen(frames):
    # Materializing the input and reference is common preparation, outside every timer.
    m=6
    source_map=JordanWigner(m)
    cases=[source_map.case(s['full']) for s in frames]
    reference=AllSectors(m,None)
    refs=[reference.spectrum(s['full']) for s in frames]
    del source_map,reference
    names=['frozen','spin_native','spin_dispatch','spin_trusted']
    measurements={name:[] for name in names}
    seed=12761
    rng=random.Random(seed)
    for _ in range(3):
        rng.shuffle(names)
        for name in names:
            start=perf_counter_ns()
            jw=JordanWigner(m) if name in ('spin_dispatch','spin_trusted') else None
            decoder=Decoder(jw) if jw is not None else None
            sectors=AllSectors(m,jw) if name!='frozen' else None
            kernel=HighestSectors(m,sectors) if sectors is not None else None
            setup_ms=(perf_counter_ns()-start)/1e6
            times,_=solve(name,frames,cases,refs,decoder,sectors,kernel)
            times[0]+=setup_ms
            measurements[name].append(times)
            del jw,decoder,sectors,kernel
    out=dict(seed=seed,rounds=3,points=[s['point'] for s in frames],times=measurements)
    (HERE/'full-cold.json').write_text(json.dumps(out,indent=1)+'\n')


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--quick',action='store_true')
    parser.add_argument('--cold',action='store_true',help='Rebuild only the maps each method needs for each N2 scan.')
    args=parser.parse_args()
    quick=args.quick
    verify_files();data=corpus();m=6
    if args.cold:
        cold_nitrogen(data['N2-ASF'])
        return
    t=perf_counter_ns();jw=JordanWigner(m);d=Decoder(jw);k=AllSectors(m,jw)
    base_ms=(perf_counter_ns()-t)/1e6
    t=perf_counter_ns();high=HighestSectors(m,k)
    out=dict(buildMs=base_ms,spinExtraMs=(perf_counter_ns()-t)/1e6,seed=11487,rounds=3,streams={})
    print('universal maps ready',round(out['buildMs']),flush=True)
    rng=random.Random(out['seed'])
    for kind in ('N2-ASF','CH2','FeS'):
        frames=data[kind][:1] if quick else data[kind]
        cases=[jw.case(s['full']) for s in frames]
        refs=[k.spectrum(s['full']) for s in frames]
        keys=['native','frozen','dispatch','spin_native','spin_dispatch','spin_trusted']
        events={name:solve(name,frames,cases,refs,d,k,high,True)[1] for name in keys}
        times={name:[] for name in keys}
        for _ in range(1 if quick else 3):
            rng.shuffle(keys)
            for name in keys: times[name].append(solve(name,frames,cases,refs,d,k,high)[0])
        out['streams'][kind]=dict(points=[s['point'] for s in frames],events=events,times=times)
        print(kind,len(frames),{n:round(float(np.median(np.sum(v,axis=1))),2) for n,v in times.items()},flush=True)
    if not quick: (HERE/'full-results.json').write_text(json.dumps(out,indent=1)+'\n')


if __name__=='__main__': main()
