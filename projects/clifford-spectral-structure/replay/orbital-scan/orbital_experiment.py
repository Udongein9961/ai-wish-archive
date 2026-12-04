"""Blind evaluation on two independent sources and matched reordering controls."""
from inputs import HERE,corpus,verify_files,np
from validate import SpinSector,dyadic,certified,row_integer,frozen_trace
from chemistry import Determinants,JordanWigner,pairs,integrals_vector
from native import FormTable,Plan,Native
from fast_direct import FastDirect
from statistics import median
from time import perf_counter_ns
from collections import Counter
import json
import hashlib
import platform
import random
import scipy


def permute(v,m,order):
    pq=pairs(m)
    h=np.empty((m,m));g=np.empty((m,)*4)
    for i,(p,q) in enumerate(pq): h[p,q]=h[q,p]=v[1+i]
    for i,(a,b) in enumerate(pairs(len(pq))):
        p,q=pq[a];r,s=pq[b]
        for u,w in ((p,q),(q,p)):
            for x,y in ((r,s),(s,r)):
                g[u,w,x,y]=g[x,y,u,w]=v[1+len(pq)+i]
    return integrals_vector(v[0],h[np.ix_(order,order)],g[np.ix_(order,order,order,order)])


def integer_native(table,v):
    nums,d=dyadic(v)
    # Factors are integer or halves in this native coefficient convention.
    weights=np.rint(2*table.map.data).astype(int)
    assert np.array_equal(weights,2*table.map.data)
    terms=weights*nums[table.map.indices]
    u=np.add.reduceat(terms,table.map.indptr[:-1])
    h=np.zeros((table.n,table.n),object)
    h[table.r,table.c]=h[table.c,table.r]=table.sign*u[table.fid]
    return h,2*d


def exact_native(table,vs,refs):
    native=Native(table)
    records=[]
    for v,ref in zip(vs,refs):
        h,d=integer_native(table,v)
        val,event=native.step(v)
        ids=native.plan.ids
        num=row_integer(h,ids[:,None]!=ids)
        certified(num,d,native.b)
        error=float(abs(val-ref).max())
        assert error/max(1.,ref[-1])<1e-9
        records.append(dict(event=event,groups=len(native.plan.groups),bound=native.b,
            row=num/d,relative=error/max(1.,ref[-1]),maxAbs=error,formsOnCut=len(native.plan.out)))
    return records


def benchmark(frames,jw,det,table,known):
    vs=[s['v'] for s in frames]
    cases=[jw.case(v) for v in vs]
    refs=[np.sort(np.linalg.svd(det.matrix(v),compute_uv=False)) for v in vs]
    raw=frozen_trace(FastDirect(),cases,vs,det)
    structure=exact_native(table,vs,refs)
    methods=['integrals_to_frozen','det','signed_forms','fixed_forms','pauli_frozen','pauli_known']
    def run(name,check=False):
        start=perf_counter_ns()
        if name=='signed_forms': instance=Native(table)
        if name in ('integrals_to_frozen','pauli_frozen','pauli_known'): instance=FastDirect(name=='pauli_known')
        times=[]
        for i,(s,v) in enumerate(zip(cases,vs)):
            begin=perf_counter_ns() if times else start
            if name=='det': val=det.spectrum(v)
            elif name=='fixed_forms': val=known.spectrum(table.map@v)
            elif name=='signed_forms': val=instance.step(v)[0]
            else: val=instance.step(jw.case(v) if name=='integrals_to_frozen' else s)[0]
            times.append((perf_counter_ns()-begin)/1e6)
            if check: assert np.max(abs(val-refs[i]))<1e-9*max(1.,refs[i][-1]),name
        return times
    samples={k:[] for k in methods}
    for k in methods: run(k,True)
    rng=random.Random(599303)
    for _ in range(15):
        rng.shuffle(methods)
        for k in methods: samples[k].append(run(k))
    return dict(points=[{k:v for k,v in s.items() if k not in ('v','full')} for s in frames],
                frozen=raw,native=structure,times=samples)


def measure_build(f,rounds=7):
    elapsed=[]
    for _ in range(rounds):
        t=perf_counter_ns();v=f();elapsed.append((perf_counter_ns()-t)/1e6)
        del v
    return elapsed


def main():
    verify_files()
    assert hashlib.sha256((HERE/'native.py').read_bytes()).hexdigest()=='8f97cbfa85afeeec29ff9cd0ffcdd410c3e5438ea6b9afc2939502fb570179de'
    data=corpus()
    out=dict(seed=599303,rounds=15,python=platform.python_version(),numpy=np.__version__,
             scipy=scipy.__version__,platform=platform.platform(),streams={},controls={},builds={},references={})
    maps={}
    for m in sorted({s[0]['m'] for s in data.values()}):
        jw,det=JordanWigner(m),Determinants(m)
        table=FormTable(det);known=Plan(table,table.spin)
        maps[m]=(jw,det,table,known)
        out['builds'][m]=dict(jw=measure_build(lambda:JordanWigner(m)),det=measure_build(lambda:Determinants(m)),
            tableExtra=measure_build(lambda:FormTable(det)),fixedExtra=measure_build(lambda:Plan(table,table.spin)),
            cells=len(table.cell),forms=table.map.shape[0])
    for kind,frames in data.items():
        if 'ref' in frames[0]:
            a=frames[0];sec=SpinSector(a['sourceM'],a['nalpha'],a['nbeta'])
            refs=[]
            for s in frames:
                e=sec.eig(s['full'])
                nearest=float(min(abs(e-s['ref'])))
                refs.append(dict(point=s['point'],nearest=nearest,lowestOffset=float(e[0]-s['ref'])))
            out['references'][kind]=refs
        res=benchmark(frames,*maps[frames[0]['m']])
        print(kind,len(frames),[(s['point'],r['groups']) for s,r in zip(frames,res['frozen']) if r['event']=='build'],
            {k:round(median(map(sum,v)),3) for k,v in res['times'].items()},flush=True)
        out['streams'][kind]=res
    # Same source operator and Fock spectrum under two additional input orderings.
    base=data['N2-ASF']
    for mode in ('sigma_first','seeded_permutations'):
        rng=np.random.default_rng(941882)
        frames=[]
        for s in base:
            if mode=='sigma_first':
                labels=s['labels'][:3]
                order=sorted(range(3),key=lambda i:labels[i]!='sigma')+[3]
            else: order=rng.permutation(4).tolist()
            v=permute(s['v'],4,order)
            v0=maps[4][1].spectrum(s['v']);v1=maps[4][1].spectrum(v)
            assert np.max(abs(v0-v1))<1e-10
            frames.append(dict(s,v=v,order=order,isospError=float(np.max(abs(v0-v1)))))
        out['controls'][mode]=benchmark(frames,*maps[4])
    (HERE/'results.json').write_text(json.dumps(out,indent=1)+'\n')


if __name__=='__main__': main()
