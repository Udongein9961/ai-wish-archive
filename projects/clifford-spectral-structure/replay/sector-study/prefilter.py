"""Reject impossible sectors by conserved occupations and spin exchange before compiling them."""
from recover import HERE,BUDGET,np
from model import SectorModel,states_for
from blind import Blind,hypotheses
from chemistry import JordanWigner
from fast_direct import FastDirect
from scan import Layout
from study import reference
from time import perf_counter_ns
import json
import random
import ast


def symmetry_tests(n,w):
    states=states_for(w)
    alpha=sum(2**i for i in range(1,n,2));beta=((1<<n)-1)^alpha
    charge=np.array([(int(s&alpha).bit_count()*(n+1)+int(s&beta).bit_count()) for s in states])
    cut=np.where(charge[:,None]!=charge)
    rank=np.full(1<<n,-1,int);rank[states]=np.arange(len(states))
    other=rank[((states&alpha)>>1)|((states&beta)<<1)]
    if min(other)<0: return cut,None,None
    sign=np.array([(-1)**(((int(s)&(int(s)>>1)&beta).bit_count())+
                         ((i^int(j))&w['phase']).bit_count()) for i,(s,j) in enumerate(zip(states,other))])
    return cut,other,sign


class Filtered(Blind):
    def __init__(self,prefer_compiled=True):
        super().__init__()
        self.tests={}
        self.previous={}
        self.prefer_compiled=prefer_compiled

    def solve(self,case):
        q=case['n']
        if q!=8: return super().solve(case)
        stack=list(hypotheses(q))
        if self.prefer_compiled:
            stack.sort(key=lambda item:(item[1],item[2]['origin'],item[2]['sites'],item[2]['columns'],
                                        item[2]['phase']) not in self.models)
        prior=self.previous.get(q)
        if prior is not None:
            stack.remove(prior);stack.insert(0,prior)
        mat=None
        compiled=0
        for trials,(name,n,w) in enumerate(stack,1):
            key=(n,w['origin'],w['sites'],w['columns'],w['phase'])
            if key not in self.models:
                if mat is None:
                    plan=Layout(case)
                    mat=plan.scatter(plan.synthesize(plan.coefficients(case)))
                    # Walsh butterflies give at most q levels of additions per entry.
                    slack=(8*q+16)*np.finfo(float).eps*sum(abs(v) for v in case['terms'].values())
                if key not in self.tests: self.tests[key]=symmetry_tests(n,w)
                cut,other,sign=self.tests[key]
                if np.max(abs(mat[cut]),initial=0)>BUDGET+slack: continue
                if other is not None:
                    diff=mat-mat[np.ix_(other,other)]*sign[:,None]*sign
                    if np.max(abs(diff))>2*(BUDGET+slack): continue
                if n not in self.jws: self.jws[n]=JordanWigner(n//2)
                self.models[key]=SectorModel(self.jws[n],w)
                compiled+=1
            m=self.models[key]
            v,b=m.candidate(case['terms'])
            if b<=BUDGET:
                self.previous[q]=(name,n,w)
                return m.spectrum(v,case['terms'].get(m.identity,0.)),dict(template=name,trials=trials,
                            built=compiled,**w,bound=b),m,v
        return FastDirect().step(case)[0],dict(template=None,trials=len(stack),built=compiled),None,None


def main():
    low=ast.literal_eval((HERE.parent/'public-study/hamiltonians.txt').read_text())
    frames=[dict(n=n,terms=ts,name=name) for name,(_,n,ts,*_) in sorted(low.items()) if n==8]
    refs=[reference(s['terms']) for s in frames]
    out={}
    for variant in ('bank','filter','reuse','frozen','dense'):
        out[variant]=dict(cold=[],repeat=[],records=[])
    rng=random.Random(32198)
    for r in range(5):
        methods=['bank','filter','reuse','frozen','dense'];rng.shuffle(methods)
        for method in methods:
            solver=FastDirect() if method=='frozen' else Blind() if method=='bank' else Filtered(prefer_compiled=method=='reuse')
            layout=None;support=None
            for kind in ('cold','repeat'):
                costs=[];records=[]
                for s,ref in zip(frames,refs):
                    t=perf_counter_ns()
                    if method=='frozen': val,event,_=solver.step(s);info=dict(event=event)
                    elif method=='dense':
                        if support!=s['terms'].keys(): layout=Layout(s);support=set(s['terms'])
                        val=np.sort(abs(np.linalg.eigvalsh(layout.scatter(layout.synthesize(layout.coefficients(s))))))
                        info={}
                    else:
                        val,info,m,v=solver.solve(s)
                        assert m is not None
                    costs.append((perf_counter_ns()-t)/1e6)
                    assert np.max(abs(val-ref))<1e-9
                    records.append(info)
                out[method][kind].append(costs)
                if r==0: out[method]['records'].append(records)
    out['names']=[s['name'] for s in frames]
    (HERE/'prefilter-results.json').write_text(json.dumps(out,indent=1)+'\n')
    for method in ('bank','filter','reuse','frozen','dense'):
        print(method,{k:np.median(np.sum(out[method][k],axis=1)) for k in ('cold','repeat')},
              [s.get('built') for s in out[method]['records'][0]])


if __name__=='__main__': main()
