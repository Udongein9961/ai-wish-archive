"""Optional verification of rounded LAPACK output, distinct from the interval reduction error."""
from collections import defaultdict
import json
from random import Random
from time import perf_counter_ns
from model import HERE,Model,inputs,np
from pointgroup import PointGroup
from bounds import U


def absnorm(a):
    a=abs(a)
    return np.sqrt(a.sum(-1).max(-1)*a.sum(-2).max(-1))*(1+16*a.shape[-1]*U)


class RootCheck:
    def __init__(self,model):
        groups=defaultdict(list)
        for sec in model.sectors:
            for a,b in sec.parts:
                groups[len(a)].append((a,b))
        self.blocks=[(np.stack([a for a,b in group]),np.stack([b for a,b in group])) for group in groups.values()]

    def check(self,t,constant,slope):
        allvals=[]
        maxbound=0.
        scalar=constant+t*slope
        for a,b in self.blocks:
            m=a+t*b
            values=np.linalg.eigvalsh(m)
            _,q=np.linalg.eigh(m)
            n=q.shape[-1]
            ident=np.eye(n)
            gamma=(n+8)*U/(1-(n+8)*U)
            center=np.rint(values.mean(axis=1))[:,None,None]
            h=m-center*ident
            d=values-center[:,:,0]
            residual=absnorm(h@q-q*d[:,None,:])
            qsize=absnorm(q)
            error=residual+gamma*(absnorm(h)+abs(d).max(1))*qsize
            error+=16*U*(absnorm(m)+abs(center[:,0,0]))*qsize
            eta=absnorm(q.transpose(0,2,1)@q-ident)+gamma*qsize**2
            assert eta.max()<1
            cap=error/(1-eta)+8*U*(absnorm(a)+abs(t)*absnorm(b))
            cap+=8*U*(abs(constant)+abs(t*slope)+abs(values).max(1))
            maxbound=max(maxbound,float(cap.max())*(1+32*U))
            allvals.extend(values.ravel()+scalar)
        return np.sort(allvals),maxbound


def main():
    data=json.loads((HERE/'timing.json').read_bytes())
    bound=json.loads((HERE/'audit.json').read_bytes())['upper']
    p,v,o=inputs()
    model=Model(p,v)
    raw=PointGroup(p,v,1e-4,'ao8/csf')
    guard=RootCheck(model)
    maximum=0.
    times=[]
    for t in data['grid']:
        start=perf_counter_ns()
        vals,err=guard.check(t,p['e'],o)
        times.append((perf_counter_ns()-start)*1e-6)
        original=raw.values(t,p['e']+t*o)
        difference=float(abs(vals-original).max())
        maximum=max(maximum,err+difference)
    assert maximum+bound<1e-9
    rng=Random(36127)
    warm=[]
    for rep in range(7):
        costs=[[],[]]
        for t in data['grid'][:128]:
            order=[0,1]
            rng.shuffle(order)
            answers=[]
            for idx in order:
                solver=(raw,model)[idx]
                start=perf_counter_ns()
                answers.append(solver.values(t,p['e']+t*o))
                costs[idx].append((perf_counter_ns()-start)*1e-6)
            assert np.array_equal(*answers)
        warm.append([float(sum(c)) for c in costs])
    out=dict(queries=len(times),maxNumericBound=maximum,maxTotalBound=maximum+bound,
             medianCheckedMs=float(np.median(times)),pairedWarmTotals=warm,
             warmMedian128=np.median(warm,axis=0).tolist())
    (HERE/'query-check.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':
    main()
