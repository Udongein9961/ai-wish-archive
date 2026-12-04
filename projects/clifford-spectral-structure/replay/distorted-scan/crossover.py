"""Measure cold and reusable-integral-map costs through a long repeated workload."""
from common import HERE,check_lock
from chemistry import JordanWigner,Determinants,np
from fast_direct import FastDirect
from experiment import load
from time import perf_counter_ns
import gzip
import json
import random


def measure(name,vs,jw,det):
    times=[]
    t0=perf_counter_ns()
    if name=='det_cold': det=Determinants(4)
    if name=='fast_cold': jw=JordanWigner(4)
    direct=FastDirect() if name.startswith('fast') else None
    for v in vs:
        t=perf_counter_ns() if times else t0
        if direct is None: det.spectrum(v)
        else: direct.step(jw.case(v))
        times.append((perf_counter_ns()-t)/1e6)
    return times


def main():
    check_lock()
    vs=[np.array(s['integrals']) for s in load('water.json.gz')]
    jw,det=JordanWigner(4),Determinants(4)
    keys=['fast_cold','det_cold','fast_ready','det_ready']
    times={k:[] for k in keys}
    rng=random.Random(724001)
    for k in keys: measure(k,vs,jw,det)
    for _ in range(9):
        rng.shuffle(keys)
        for k in keys: times[k].append(measure(k,vs*48,jw,det))
    payload=dict(seed=724001,sweeps=48,pointsPerSweep=len(vs),roundMs=times)
    (HERE/'crossover.json.gz').write_bytes(gzip.compress(json.dumps(payload,separators=(',',':')).encode(),mtime=0))
    for state in ('cold','ready'):
        gap=np.cumsum(times['det_'+state],axis=1)-np.cumsum(times['fast_'+state],axis=1)
        med=np.median(gap,axis=0)
        print(state,'last sustained lead starts at',2+np.flatnonzero(med>=0)[-1] if np.any(med>=0) else 1,
              'last gap',med[-1],flush=True)


if __name__=='__main__':
    main()
