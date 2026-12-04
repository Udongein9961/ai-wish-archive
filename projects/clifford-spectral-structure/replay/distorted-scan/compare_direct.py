"""Post-holdout engineering comparisons on the same end point and warm/cold inputs."""
from common import HERE,check_lock
from experiment import load,make
from chemistry import JordanWigner,Determinants
from direct import Direct
from fast_direct import FastDirect
from scan import np,Layout,group_ids
from time import perf_counter_ns
from statistics import median
import json
import random
import tracemalloc
from scipy.sparse import csr_matrix


def model(k):
    if k in ('fast','fast_known'): return FastDirect(k=='fast_known')
    if k in ('direct','direct_known'): return Direct(k=='direct_known')
    return make(k)


def run(k,frames,mem=False):
    times=[];peaks=[];retained=[]
    if mem: tracemalloc.start()
    t=perf_counter_ns()
    m=model(k)
    for i,s in enumerate(frames):
        if mem: tracemalloc.reset_peak()
        start=perf_counter_ns() if i else t
        m.step(s)
        times.append((perf_counter_ns()-start)/1e6)
        if mem:
            now,peak=tracemalloc.get_traced_memory()
            retained.append(now);peaks.append(peak)
    if mem: tracemalloc.stop()
    return dict(roundMs=times,peakBytes=peaks,residentBytes=retained)


def repeated(k,vs):
    timings=[]
    t=perf_counter_ns()
    if k=='native_det': det=Determinants(4)
    else:
        jw=JordanWigner(4)
        mod=model(k)
    for i,v in enumerate(vs):
        start=perf_counter_ns() if i else t
        if k=='native_det': det.spectrum(v)
        else: mod.step(jw.case(v))
        timings.append((perf_counter_ns()-start)/1e6)
    return timings


def main():
    check_lock()
    water=load('water.json.gz');heh=load('heh.json.gz')
    jw,det=JordanWigner(4),Determinants(4)
    vs=[np.array(s['integrals']) for s in water]
    fs=[dict(jw.case(v),id=s['id']) for s,v in zip(water,vs)]
    rng=random.Random(426903)
    out=dict(seed=426903)
    for name,frames,matrices in (
            ('H2O',fs,[det.matrix(v) for v in vs]),
            ('HeH+',heh,[csr_matrix((s['csr'][2],s['csr'][1],s['csr'][0]),shape=s['shape']).toarray() for s in heh])):
        keys=['frozen','packed','bank','direct','direct_known','fast','fast_known','spin_parity','whole']
        solvers={k:model(k) for k in keys}
        errs={k:0. for k in keys}
        points=[]
        for s,a in zip(frames,matrices):
            ref=np.sort(np.linalg.svd(a,compute_uv=False))
            for k in keys:
                v,event,_=solvers[k].step(s)
                errs[k]=max(errs[k],float(np.max(abs(v-ref))/max(1.,ref[-1])))
            direct=solvers['direct']; frozen=solvers['frozen']
            assert np.array_equal(frozen.cut,direct.cut)
            p=direct.p
            q=[float(v).as_integer_ratio() for v in p.coefficients(s)]
            den=max(d for _,d in q)
            a_int=p.scatter(p.synthesize(np.array([b*(den//d) for b,d in q],dtype=object)))
            row=int(np.where(direct.cut,abs(a_int),0).sum(axis=1).max())
            top,bot=direct.b.as_integer_ratio()
            assert row*bot<=top*den
            fast=solvers['fast']
            assert np.array_equal(fast.cut,direct.cut) and fast.cert.matrix.shape==direct.cert.matrix.shape
            top,bot=fast.b.as_integer_ratio()
            assert row*bot<=top*den
            points.append(dict(bound=direct.b,row=row/den,lowerNNZ=direct.batch.map.nnz,forms=direct.cert.matrix.shape[0]))
        assert max(errs.values())<1e-9
        stats={k:dict(roundMs=[],memory=run(k,frames,True),relative=errs[k]) for k in keys}
        for k in keys: stats[k]['memory'].pop('roundMs')
        for _ in range(9):
            rng.shuffle(keys)
            for k in keys: stats[k]['roundMs'].append(run(k,frames)['roundMs'])
        out[name]=dict(times=stats,points=points)
        print(name,{k:round(median(map(sum,s['roundMs'])),3) for k,s in stats.items()},flush=True)
    costs={k:[] for k in ('native_det','packed','direct','fast','fast_known')}
    ks=list(costs)
    for _ in range(9):
        rng.shuffle(ks)
        for k in ks: costs[k].append(repeated(k,vs*4))
    out['fourSweeps']=costs
    print('four sweeps',{k:round(median(map(sum,ts)),2) for k,ts in costs.items()},flush=True)
    (HERE/'direct-results.json').write_text(json.dumps(out,indent=1)+'\n')


if __name__=='__main__':
    main()
