"""After depth four, buy one level when observed fallback debt pays for the preceding layer."""
import gc
import json
from random import Random
from time import perf_counter_ns
import numpy as np
import pyscf
from projector_bench import HERE,reference
from projector_online import DEPTHS,MODEL_NS,Online
from projector_online_bench import make
from projector_refine import Refine
from projector_refine_bench import heldout
from projector_response import SPAN,assemble
from projector_two_sided_bench import errors


class Staircase(Online):
    def __init__(self,h,v,o):
        super().__init__(h,v,o)
        self.training.close()
        self.model,self.training=Refine.progressive(h,v,o,(2,*range(4,19)))
        self.tail_price=None
        self.finished=False

    def values(self,t):
        if self.finished:
            return self.model.values(t)
        if self.tail_price is None:
            result=super().values(t)
            if self.stage==len(DEPTHS):
                self.finished=True
            elif self.stage==2:
                self.tail_price=max(1,self.events[-1]['ns']//2)
            return result
        if self.credit>=self.tail_price:
            start=perf_counter_ns()
            depth=next(self.training)
            cost=perf_counter_ns()-start
            self.events.append(dict(query=self.count+1,depth=depth,credit=self.credit,ns=cost,
                                    price=self.tail_price,nodes=sum(s['newNodes'] for s in self.model.stages)))
            self.tail_price=max(1,cost)
            self.credit=0
            self.finished=min(self.model.lookup)>=0 or depth==18
            if self.finished:
                self.training.close()
        self.count+=1
        start=perf_counter_ns()
        result=self.model.values(t)
        if self.model.route=='direct' and not self.finished:
            self.credit+=max(0,perf_counter_ns()-start-MODEL_NS)
        return result


def workloads():
    for ratio,label in [(15/16,'fifteen-sixteenths'),(19/16,'nineteen-sixteenths')]:
        for name,p,o in heldout(ratio,label):
            if '2.5@' not in name:
                continue
            if ratio==15/16:
                points=np.random.default_rng(912487).uniform(-SPAN,SPAN,65536)
                yield 'known-edge',name,p,o,points[np.argsort(-abs(points))][:16384]
            else:
                points=np.random.default_rng(301753).uniform(-SPAN,SPAN,32768)
                yield 'new-mixed',name,p,o,points
                yield 'new-edge',name,p,o,points[np.argsort(-abs(points))]


def main():
    assert pyscf.lib.num_threads()==1
    rng=Random(348205)
    horizons=[1,512,2048,8192,16384,32768]
    cases={}
    methods=['subset','d2','d4','d6','d8','d18','online','staircase']
    for tag,name,p,o,ts in workloads():
        runs=[]
        ks=[k for k in horizons if k<=len(ts)]
        probes=set(np.linspace(0,len(ts)-1,129,dtype=int))
        for rep in range(3):
            order=rng.sample(methods,len(methods))
            times={}
            events={}
            for method in order:
                gc.collect()
                elapsed=np.empty(len(ts),dtype=np.int64)
                start=perf_counter_ns()
                args=(*assemble(p),o)
                solver=Staircase(*args) if method=='staircase' else make(method,*args)
                for k,t in enumerate(ts):
                    solver.values(t)
                    elapsed[k]=perf_counter_ns()-start
                times[method]=elapsed[np.array(ks)-1].tolist()
                if method in ('online','staircase'):
                    events[method]=solver.events
                    for e in solver.events:
                        i=e['query']-1
                        probes.update([i-1,i])
                        assert elapsed[i]-elapsed[i-1]>=e['ns']
                    if method=='staircase':
                        for prev,e in zip(solver.events[1:],solver.events[2:]):
                            assert e['depth']==prev['depth']+1 and e['credit']>=e['price']
                            assert e['price']==max(1,prev['ns']//(2 if prev['depth']==4 else 1))
            runs.append(dict(order=order,ns=times,events=events))
        # Independent PySCF targets evaluated on each actually deployed depth and switch boundary.
        indices=np.array(sorted(probes))
        refs=reference(p,ts[indices],o)
        h,v=assemble(p)
        checked={}
        fixed={}
        for run in runs:
            for strategy,changes in run['events'].items():
                boundaries=[0,*[e['query']-1 for e in changes],len(ts)]
                depths=[0,*[e['depth'] for e in changes]]
                for (lo,hi),depth in zip(zip(boundaries,boundaries[1:]),depths,strict=True):
                    if depth not in fixed:
                        fixed[depth]=make('d'+str(depth) if depth else 'subset',h,v,o)
                    solver=fixed[depth]
                    for j in np.flatnonzero((indices>=lo)&(indices<hi)):
                        key=(depth,int(indices[j]))
                        if key not in checked:
                            checked[key]=float(max(errors(solver.values(ts[key[1]]),refs[j],op=True)))
        assert max(checked.values())<1e-6
        stats={m:(np.median([r['ns'][m] for r in runs],axis=0)*1e-6).tolist() for m in methods}
        cases[tag]=dict(operator=name,horizons=ks,runs=runs,ms=stats,checked=len(checked),peak=max(checked.values()))
        print(tag,ks[-1],{m:round(stats[m][-1],1) for m in methods},flush=True)
    (HERE/'projector-online-steps.json').write_text(json.dumps(cases,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
