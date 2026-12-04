"""Paired single-thread full-spectrum timings from the same reduced Pauli dictionaries."""
from recover import HERE, BUDGET, np, search, near_sector
from study import setup, trajectories, reference
from model import SectorModel
from chemistry import JordanWigner
from fast_direct import FastDirect
from scan import Layout
from time import perf_counter_ns
import json
import random
import platform
import scipy


def stream(method,frames,m=None):
    tic=perf_counter_ns()
    fast=FastDirect() if method in ('frozen','certified') else None
    plan=None
    times=[];last=None
    for s in frames:
        if times: tic=perf_counter_ns()
        if method=='frozen':
            last=fast.step(s)[0]
        elif method=='dense':
            if plan is None or keys!=s['terms'].keys():
                plan=Layout(s);keys=set(s['terms'])
            h=plan.scatter(plan.synthesize(plan.coefficients(s)))
            last=np.sort(abs(np.linalg.eigvalsh(h)))
        else:
            v,b=m.candidate(s['terms'],trusted=method=='trusted')
            if b is not None and b>BUDGET: last=fast.step(s)[0]
            else: last=m.spectrum(v,s['terms'].get(m.identity,0.))
        times.append((perf_counter_ns()-tic)/1e6)
    return times,last


def timers(frames,m,rounds,rng):
    names=['dense','frozen','trusted','certified']
    out={k:[] for k in names}
    ref=reference(frames[-1]['terms'])
    for name in names:
        _,last=stream(name,frames,m)
        assert max(abs(ref-last))<1e-9
    for _ in range(rounds):
        rng.shuffle(names)
        for k in names: out[k].append(stream(k,frames,m)[0])
    return out


def cold(frames,parent,target,known_w,rounds,rng):
    methods=['dense','frozen','trusted','certified','discover']
    out={k:[] for k in methods}
    for _ in range(rounds):
        rng.shuffle(methods)
        for method in methods:
            t=perf_counter_ns()
            if method in ('dense','frozen'): setup_ms=0.; m=None
            else:
                w=known_w
                if method=='discover':
                    rec=search(parent,target)
                    if not rec.get('witness'): rec=search(parent,target,1e-4)
                    if not rec.get('witness'): rec=near_sector(parent,target)
                    w=rec['witness']
                jw=JordanWigner(len(next(iter(parent)))//2)
                m=SectorModel(jw,w)
                setup_ms=(perf_counter_ns()-t)/1e6
            k='certified' if method=='discover' else method
            times,_=stream(k,frames,m)
            times[0]+=setup_ms
            out[method].append(times)
    return out


def summarize(rounds):
    t=np.array(rounds)
    return [round(float(u),3) for u in (np.median(t[:,0]),np.median(t[:,1:].sum(1)),np.median(t.sum(1)))]


def main():
    data,models=setup()
    runs,_=trajectories(models)
    seed=71093;rng=random.Random(seed)
    out=dict(seed=seed,numpy=np.__version__,scipy=scipy.__version__,python=platform.python_version(),
             rounds=15,coldRounds=5,original={},scans={},cold={})
    for name,(_,m) in models.items():
        low=data[name][1]
        frame=[dict(n=len(m.identity),terms=low)]
        out['original'][name]=timers(frame,m,15,rng)
    for name,frames in runs.items():
        w,m=models[frames[0]['template']]
        out['scans'][name]=timers(frames,m,15,rng)
        parent,target=data[frames[0]['template']]
        out['cold'][name]=cold(frames,parent,target,w,5,rng)
        for section in ('scans','cold'):
            print(section,name,{k:summarize(ts) for k,ts in out[section][name].items()},flush=True)
    (HERE/'timings.json').write_text(json.dumps(out,separators=(',',':'))+'\n')


if __name__=='__main__': main()
