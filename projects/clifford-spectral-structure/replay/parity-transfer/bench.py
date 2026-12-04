"""Measure full eigenvalue outputs, including physical-layout setup and selective extract I/O."""
import gc
import json
import platform
from random import Random
from time import perf_counter_ns
from data import HERE,ParityReuse,direct_spin1,groups,load,load_one,native_states,np,published
from routes import Exchange,NativeBlocks,SupportLookup,SwapTracker,csr_budget,csr_parts,sparse_matrices,spectrum
import pyscf
import scipy


class Route:
    def __init__(self,mode,p):
        self.exchange=None
        self.method=mode.removesuffix('+swap')
        self.cache={}
        if self.method in ('csrLabels','labels','labelsRefined','fresh','frozen','lookup','transport') or '+' in mode:
            self.a,self.b,self.ids=native_states(p)
        if '+' in mode:
            assert p.a==p.b
            self.exchange=Exchange(len(self.a))
        if self.method=='frozen':
            self.detect=ParityReuse(self.a,self.b)
        if self.method=='lookup':
            self.detect=SupportLookup(p.m,self.a,self.b)
        if self.method=='transport':
            self.detect=SwapTracker(p.m,self.a,self.b)
        if self.method=='labelsRefined':
            self.last_count=0
            self.detect=None
        if not self.method.startswith('csr') and self.method!='pspace':
            self.native=NativeBlocks(p.m,p.a,p.b)

    def solve(self,p):
        name=self.method
        if name=='pspace':
            _,mat=direct_spin1.pspace(p.h,p.g,p.m,(p.a,p.b),np=100000)
            return np.linalg.eigvalsh(mat)+p.e
        if name in ('labels','csrLabels','labelsRefined'):
            if p.masks not in self.cache:
                self.cache[p.masks]=published(self.ids,p.masks)
            ix=self.cache[p.masks]
            if name=='labelsRefined':
                if len(ix)<self.last_count:
                    if self.detect is None:
                        self.detect=SupportLookup(p.m,self.a,self.b)
                    extra=self.detect.step(p.h,p.g)
                    if len(extra)>len(ix):
                        ix=extra
                self.last_count=len(ix)
        elif name in ('frozen','lookup','transport'):
            ix=self.detect.step(p.h,p.g)
        elif name=='fresh':
            ix=groups(p.h,p.g,self.a,self.b)[0]
        elif name=='csrGraph':
            ix=csr_parts(p.ref)
        elif name=='csrBudget':
            ix=csr_budget(p.ref)
        else:
            ix=[]
        if name.startswith('csr'):
            return spectrum(sparse_matrices(p.ref,ix),0.,self.exchange)
        return spectrum(self.native.matrices(p.h,p.g,ix),p.e,self.exchange)


def run(seq,src,modes,trials):
    refs=[np.linalg.eigvalsh(p.ref.toarray()) for p in seq]
    result=[]
    rng=Random(13491)
    for rep in range(trials):
        rng.shuffle(modes)
        for mode in modes:
            gc.collect()
            times=[];io=[];errs=[]
            route=None
            for row,target in zip(src,refs,strict=True):
                start=perf_counter_ns()
                p=load_one(HERE/row['path'],row['molecule'],row['r'],
                           'csr' if mode.startswith('csr') else 'integrals', 'labels' in mode.lower())
                loaded=perf_counter_ns()
                if route is None:
                    route=Route(mode,p)
                v=route.solve(p)
                done=perf_counter_ns()
                errs.append(float(max(abs(v-target))))
                assert errs[-1]<1e-9,(mode,p.name,p.r,errs[-1])
                times.append((done-start)/1e6)
                io.append((loaded-start)/1e6)
            result.append(dict(rep=rep,mode=mode,totalSteps=times,read=io,maxError=max(errs)))
        print(seq[0].name,'timing',rep+1,'/',trials,flush=True)
    return result


if __name__=='__main__':
    scans=load()
    source=json.loads((HERE/'sources.json').read_bytes())['entries']
    modes=['pspace','whole','fresh','frozen','lookup','transport','labels','csrGraph','csrBudget','csrBudget+swap','csrLabels',
           'lookup+swap','labels+swap','labelsRefined+swap','transport+swap','csrGraph+swap','csrLabels+swap','frozen+swap']
    result={}
    for name,seq in scans.items():
        result[name]=run(seq,[s for s in source if s['molecule']==name],modes.copy(),7)
    result['runtime']=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                           pyscf=pyscf.__version__,threads=pyscf.lib.num_threads(),cpu=platform.processor())
    (HERE/'timings.json').write_text(json.dumps(result,indent=1)+'\n')
