"""Cold-start timings, a trusted Pauli competitor and a spectral exclusion test."""
from inputs import HERE,np,verify_files,corpus
from spin import Decoder,Dispatch,SpinKernel
from fast_direct import FastDirect
from chemistry import JordanWigner,Determinants
from scan import Layout
from dispatch_test import reference
from corpus import cases
from time import perf_counter_ns
import gzip
import json
import random


class Trusted:
    """Known spin-free source. Only the independent Pauli coefficients are read."""
    def __init__(self,d,k):
        self.words=[d.words[i] for i in d.pick]
        self.d=d;self.k=k

    def step(self,s):
        ts=s['terms']
        chosen=np.fromiter((ts.get(w,0.) for w in self.words),float,len(self.words))
        return self.k.spectrum(self.d.decoder@chosen,ts.get(self.d.identity,0.))


def separated(values,gap):
    last=values[0];count=1
    for val in values[1:]:
        if val-last>gap:
            count+=1;last=val
    return count


def exclusion(s,limit):
    p=Layout(s);c=p.coefficients(s);h=p.scatter(p.synthesize(c))
    assert np.array_equal(h,h.T)
    eig,v=np.linalg.eigh(h);N=p.size;eps=np.finfo(float).eps
    basis=abs(v);largest=max(abs(eig))
    # Absolute GEMM rounding bounds and subtraction/positive-row-sum margins.
    def upper(x): return float(x.sum(axis=1).max()*(1+8*N*eps))
    gram=upper(abs(v.T@v-np.eye(N))+(8*N*eps)*(basis.T@basis+np.eye(N)))
    residual=upper(abs((v*eig)@v.T-h)+(8*N*eps)*((basis*abs(eig))@basis.T+abs(h)))
    assembly=4*p.width*eps*sum(abs(c))
    assert gram<0.1
    # The nearest orthogonal matrix Q obeys ||V-Q||_2 <= ||V.T V-I||_2.
    rad=(residual+largest*gram*(2+gram)+assembly)*(1+8*N*eps)
    vals=np.sort(abs(eig))
    lo=0.;hi=float(vals[-1]-vals[0])
    for _ in range(55):
        mid=(lo+hi)/2
        if separated(vals,mid)>limit: lo=mid
        else: hi=mid
    lower=lo/2-rad
    return dict(name=s['name'],n=s['n'],limit=limit,certifiedSeparated=separated(vals,2*(1e-10+rad)),
                eigRadius=rad,distanceLower=lower)


def timer(method,frames,maps):
    t0=perf_counter_ns();jw,det,d,k=maps
    if method=='cold_dispatch':
        m=frames[0]['n']//2
        jw=JordanWigner(m);det=Determinants(m);d=Decoder(jw);k=SpinKernel(m,det,jw)
    obj=FastDirect() if method=='frozen' else Trusted(d,k) if method=='trusted' else Dispatch(d,k)
    ms=[]
    for s in frames:
        t=perf_counter_ns() if ms else t0
        obj.step(s)
        ms.append((perf_counter_ns()-t)/1e6)
    return ms


def main():
    verify_files();maps={}
    for m in range(1,5):
        jw=JordanWigner(m);det=Determinants(m)
        maps[m]=(jw,det,Decoder(jw),SpinKernel(m,det,jw))
    old=[s for s in cases()[0] if s['domain']=='chem' and s['n']%2==0]
    excluded=[exclusion(s,sum(maps[s['n']//2][3].widths)) for s in old]
    print('spectral exclusions',[(s['name'],s['certifiedSeparated'],s['distanceLower']) for s in excluded],flush=True)
    curves={name:[dict(maps[s['m']][0].case(s['v']),id=s['point']) for s in ss] for name,ss in corpus().items()}
    for file in ('geometry-scan/scan.json.gz','distorted-scan/heh.json.gz'):
        for s in json.loads(gzip.decompress((HERE.parent/file).read_bytes())): curves.setdefault(s['molecule'],[]).append(s)
    rng=random.Random(866031);out=dict(excluded=excluded,rounds=15,seed=866031,warm={})
    for kind,ss in curves.items():
        mem=maps[ss[0]['n']//2]; trusted=Trusted(*mem[2:])
        for s in ss:
            ref=reference(s)
            assert np.max(abs(ref-trusted.step(s)))<1e-9*max(1,ref[-1])
        keys=['frozen','ready_dispatch','trusted'];samples={k:[] for k in keys}
        for k in keys: timer(k,ss,mem)
        for _ in range(15):
            rng.shuffle(keys)
            for k in keys:samples[k].append(timer(k,ss,mem))
        out['warm'][kind]=samples
    ss=curves['H4']*16;mem=maps[4];keys=['frozen','cold_dispatch','ready_dispatch'];samples={k:[] for k in keys}
    for k in keys: timer(k,ss,mem)
    for _ in range(9):
        rng.shuffle(keys)
        for k in keys:samples[k].append(timer(k,ss,mem))
    out['H4replay']=samples
    (HERE/'limits.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0))


if __name__=='__main__': main()
