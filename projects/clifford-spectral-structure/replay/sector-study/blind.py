"""Fixed template search on the reduced table alone. The sole fitted template is HF."""
from recover import HERE,np,BUDGET
from model import SectorModel
from chemistry import JordanWigner
from study import reference
from fast_direct import FastDirect
from time import perf_counter_ns
from statistics import median
import ast
import json
from fractions import Fraction

HF='H1-F1_STO-3G_singlet'
HF_SITES=(0,1,2,3,4,5,6,8)
HF_COLUMNS=(1025,2050,1028,2056,1040,2080,3264,3840)


def hypotheses(q):
    if q%2: return
    layouts=[]
    if q==8:
        layouts.append(('HF',12,HF_SITES,HF_COLUMNS))
    sites=tuple(range(q))
    columns=tuple(1<<i | 1<<(q+i%2) for i in sites)
    layouts.append(('spinParity',q+2,sites,columns))
    for name,n,kept,cols in layouts:
        removed=sorted(set(range(n))-set(kept))
        for syndrome in [2**len(removed)-1,*range(2**len(removed)-1)]:
            origin=sum(((syndrome>>i)&1)<<j for i,j in enumerate(removed))
            clifford=sum(((column&origin).bit_count()%2)<<i for i,column in enumerate(cols))
            for phase in dict.fromkeys((clifford,0)):
                yield name,n,dict(origin=origin,sites=kept,columns=cols,phase=phase)


class Blind:
    def __init__(self):
        self.jws={};self.models={}

    def candidates(self,case):
        for name,n,w in hypotheses(case['n']):
            key=(n,w['origin'],w['sites'],w['columns'],w['phase'])
            if key not in self.models:
                if n not in self.jws: self.jws[n]=JordanWigner(n//2)
                self.models[key]=SectorModel(self.jws[n],w)
            m=self.models[key]
            yield name,w,m

    def solve(self,case):
        trials=0
        for name,w,m in self.candidates(case):
            trials+=1
            v,b=m.candidate(case['terms'])
            if b<=BUDGET:
                val=m.spectrum(v,case['terms'].get(m.identity,0.))
                return val,dict(template=name,**w,trials=trials,bound=b),m,v
        return FastDirect().step(case)[0],dict(template=None,trials=trials),None,None


def main():
    data=ast.literal_eval((HERE.parent/'public-study/hamiltonians.txt').read_text())
    results={}
    catalogue=Blind()
    for name,(_,q,terms,*_) in sorted(data.items()):
        if q not in (2,6,8): continue
        case=dict(n=q,terms=terms)
        ref=reference(terms)
        ms=[];warm=[]
        for repeat in range(3):
            t=perf_counter_ns();search=Blind()
            val,r,m,v=search.solve(case);ms.append((perf_counter_ns()-t)/1e6)
            assert np.max(abs(val-ref))<1e-9
            if m is not None:
                exact=m.exact(terms,v)
                assert exact<=Fraction(r['bound'])
                r['exact']=float(exact)
            if repeat==0:
                for _ in range(15):
                    t=perf_counter_ns();search.solve(case);warm.append((perf_counter_ns()-t)/1e6)
        r.update(coldMs=ms,warmMs=warm,error=float(max(abs(val-ref))))
        r['allFits']=[]
        for label,w,model in catalogue.candidates(case):
            coef,bound=model.candidate(terms)
            if bound>BUDGET: continue
            exact=model.exact(terms,coef)
            assert exact<=Fraction(bound)
            r['allFits'].append(dict(template=label,**w,exact=float(exact)))
        results[name]=r
        print(name,r['template'],r['trials'],round(median(ms),2),round(median(warm),3),flush=True)
    (HERE/'blind-results.json').write_text(json.dumps(results,indent=1)+'\n')


if __name__=='__main__': main()
