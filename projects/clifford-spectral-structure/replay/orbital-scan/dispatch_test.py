from inputs import HERE,corpus,verify_files,np
from chemistry import JordanWigner,Determinants
from spin import SpinKernel,Decoder,Dispatch
from fast_direct import FastDirect
from scan import Layout
from validate import dyadic,certified
from orbital_experiment import measure_build
from scipy.sparse import csr_matrix
from time import perf_counter_ns
from statistics import median
from collections import Counter,defaultdict
import json
import gzip
import random
import hashlib


def exact_residual(s,d):
    terms=s['terms']
    c=np.array([terms.get(w,0.) for w in d.words])
    v=d.decoder@c[d.pick]
    extra=[x for w,x in terms.items() if w not in d.allowed]
    nums,den=dyadic(np.r_[v,c,extra])
    k=len(v);n=len(c);M=d.encoder
    values,scale=dyadic(M.data)
    encoded=np.add.reduceat(values*nums[:k][M.indices],M.indptr[:-1])
    residual=sum(abs(encoded-scale*nums[k:k+n]))+scale*sum(abs(nums[k+n:]))
    return int(residual),den*scale


def reference(s):
    if 'csr' in s:
        ptr,ix,val=s['csr']
        a=csr_matrix((val,ix,ptr),shape=s['shape']).toarray()
    else:
        p=Layout(s);a=p.scatter(p.synthesize(p.coefficients(s)))
    return np.sort(np.linalg.svd(a,compute_uv=False))


def verify_cases(cases,d,k,refs):
    alg=Dispatch(d,k);rows=[]
    for s,ref in zip(cases,refs):
        val,event=alg.step(s)
        a,b=exact_residual(s,d);certified(a,b,alg.b)
        error=float(np.max(abs(val-ref)));relative=error/max(1.,ref[-1])
        assert relative<1e-9,(s.get('name',''),event,relative)
        rows.append(dict(id=s.get('distance',s.get('name')),n=s['n'],event=event,bound=alg.b,
                         exactResidual=a/b,maxAbs=error,relative=relative))
    return rows


def timed(name,cases,vs,d,k,jw,det):
    times=[]
    start=perf_counter_ns()
    if name in ('dispatch','bridge_dispatch','trust'): alg=Dispatch(d,k)
    if name in ('frozen','known'): alg=FastDirect(name=='known')
    for i,s in enumerate(cases):
        t=perf_counter_ns() if i else start
        if name in ('frozen','known','dispatch'): alg.step(s)
        elif name=='bridge_dispatch': alg.step(jw.case(vs[i]))
        elif name=='det': det.spectrum(vs[i])
        elif name=='spin': k.spectrum(vs[i])
        else: raise KeyError(name)
        times.append((perf_counter_ns()-t)/1e6)
    return times


def time_methods(cs,vs,maps):
    jw,det,d,k=maps
    keys=['frozen','known','dispatch']
    if vs is not None: keys+=['det','spin','bridge_dispatch']
    rng=random.Random(76743);rr={name:[] for name in keys}
    for name in keys: timed(name,cs,vs,d,k,jw,det)
    for _ in range(15):
        rng.shuffle(keys)
        for name in keys: rr[name].append(timed(name,cs,vs,d,k,jw,det))
    return rr


def main():
    verify_files()
    assert hashlib.sha256((HERE/'spin.py').read_bytes()).hexdigest()=='a0d6d660ec59792bb0f3d441b8afd731d76f392df353f8c429348f25079ca299'
    data=corpus()
    from corpus import cases
    old,excluded=cases();old=[s for s in old if s['domain']=='chem']
    archived=defaultdict(list)
    for path in ('geometry-scan/scan.json.gz','distorted-scan/heh.json.gz'):
        for s in json.loads(gzip.decompress((HERE.parent/path).read_bytes())):
            archived[s['molecule']].append(s)
    out=dict(rounds=15,seed=76743,main={},published={},controls=[],builds={},otherExclusions=excluded)
    maps={}
    for m in sorted({s['n']//2 for s in old if s['n']%2==0}|{2,3,4}):
        jw,det=JordanWigner(m),Determinants(m)
        dec,kernel=Decoder(jw),SpinKernel(m,det,jw);maps[m]=(jw,det,dec,kernel)
        out['builds'][m]=dict(kernelExtra=measure_build(lambda:SpinKernel(m,det,jw)),
            decoderExtra=measure_build(lambda:Decoder(jw)),multiplets=sum(kernel.widths),
            dimensions=kernel.widths,decodeRows=dec.encoder.shape[1])
    for kind,frames in data.items():
        mp=maps[frames[0]['m']];jw,det,d,k=mp
        vs=[s['v'] for s in frames];cs=[dict(jw.case(s['v']),distance=s['point']) for s in frames]
        refs=[np.sort(np.linalg.svd(det.matrix(v),compute_uv=False)) for v in vs]
        assert all(np.max(abs(k.spectrum(v)-ref))<1e-9*max(1.,ref[-1]) for v,ref in zip(vs,refs))
        out['main'][kind]=dict(points=verify_cases(cs,d,k,refs),times=time_methods(cs,vs,mp))
    for kind,cs in archived.items():
        mp=maps[cs[0]['n']//2];d,k=mp[2:]
        out['published'][kind]=dict(points=verify_cases(cs,d,k,map(reference,cs)),times=time_methods(cs,None,mp))
    optional=[]
    for s in old:
        if s['n']%2:
            optional.append(dict(id=s['name'],event='unsupported_odd_width',n=s['n']));continue
        d,k=maps[s['n']//2][2:]
        optional+=verify_cases([s],d,k,[reference(s)])
    out['published']['otherChemistry']=dict(points=optional)
    # The altered operators remain real Hermitian. Treat them separately from source data.
    for source in ('N2-ASF','CH2','FeS','H8'):
        f=data[source][0];jw,det,d,k=maps[f['m']]
        case=jw.case(f['v']);n=case['n']
        w='Z'+'I'*(n-1)
        for word,delta in [(w,1e-13),(w,1e-4),('Z'*6+'I'*(n-6),0.01)]:
            ts=dict(case['terms']);ts[word]=ts.get(word,0.)+delta
            changed=dict(case,terms=ts)
            ref=reference(changed)
            rec=verify_cases([changed],d,k,[ref])[0]
            c=np.array([ts.get(w,0.) for w in d.words]);v=d.decoder@c[d.pick]
            naive=k.spectrum(v,ts.get(d.identity,0.))
            rec.update(source=source,word=word,delta=delta,unchecked=float(np.max(abs(naive-ref))))
            out['controls'].append(rec)
    (HERE/'dispatch-results.json').write_text(json.dumps(out,indent=1)+'\n')
    for group in ('main','published'):
        for name,z in out[group].items():
            print(name,dict(Counter(p['event'] for p in z['points'])),
                  {k:round(median(map(sum,v)),3) for k,v in z.get('times',{}).items()})


if __name__=='__main__': main()
