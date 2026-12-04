"""Single-threaded, randomized, paired first and repeated full-spectrum costs in ms."""
import gc
import json
from random import Random
from time import perf_counter_ns
from certificate import BUDGET,cap,norms,witness
from common import full
from engine import Engine
from operators import FILES,HERE,blocks,case,matrix,np,propose
from response import Coverage,assignment,spin_parts
from pointgroup import PointGroup
from transfer import inputs


def ms(start):
    return (perf_counter_ns()-start)*1e-6


def single(p,mode):
    if mode!='gap':
        return Engine(len(p['h']),p['a'],p['b'],mode).solve(p),None
    h,g,_,ix,_ = propose(p,'raw')
    mat = matrix(p,h,g)
    a,c,b = blocks(mat,ix)
    if norms(b)[0]<=BUDGET:
        energies = np.sort(np.r_[np.linalg.eigvalsh(a),np.linalg.eigvalsh(c)])
        tag = 'first'
    else:
        x,energies,_ = witness(a,c,b)
        tag = 'gap'
        if cap(a,c,b,x)>BUDGET:
            energies = np.linalg.eigvalsh(mat)
            tag = 'whole'
    return energies+p['e'],tag


def static_bench():
    rng = Random(524830)
    tests = [(name,case(name)) for name in FILES]+list(inputs())
    result={}
    for name,p in tests:
        ref = full(p['h'],p['g'],p['e'],p['a'],p['b'])
        methods = ['gap','whole','whole+csf','frozen','sector+csf']
        if p['a']==p['b']:
            methods+=['whole+spin','lab+spin']
        rows=[]
        for rep in range(7):
            rng.shuffle(methods)
            for mode in methods:
                gc.collect()
                start = perf_counter_ns()
                vals,tag = single(p,mode)
                dt=ms(start)
                err=float(max(abs(vals-ref)))
                assert err<BUDGET,(name,mode,err)
                rows.append(dict(rep=rep,mode=mode,ms=dt,maxError=err,route=tag))
        result[name]=rows
    return result


class Family:
    def __init__(self,p,v,width,mode):
        source,spin = mode.split('/')
        self.base = matrix(p,p['h'],p['g'])
        slope = matrix(p,v,np.zeros_like(p['g']))
        ids=np.arange(len(self.base))
        self.cover=None
        if source=='whole':
            self.whole=spin_parts(p,self.base,slope,[ids],spin)
        else:
            mask=assignment(p,source)
            self.cover=Coverage(self.base,slope,mask,width)
            self.parts=spin_parts(p,self.base,slope,[ids[mask],ids[~mask]],spin)
            if any(b>BUDGET for _,_,b in self.cover.leaves):
                self.whole=spin_parts(p,self.base,slope,[ids],spin)

    def values(self,t,scalar):
        parts=self.parts if self.cover and self.cover.allowed(t) else self.whole
        return np.sort(np.concatenate([np.linalg.eigvalsh(a+t*b) for a,b in parts]))+scalar


def response_bench(domain=False):
    p=case('N2')
    with np.load(HERE/'quadrupole.npz') as z:
        v,offset=z['v'],z['e'].item()
    width=1e-4
    grid=np.linspace(-width,width,128)
    refs=[full(p['h']+t*v,p['g'],p['e']+t*offset,p['a'],p['b']) for t in grid]
    modes=['whole/none','whole/exchange','whole/csf','auto/none','auto/exchange','auto/csf','inversion/csf']
    if domain:
        modes=['whole/csf','auto/csf','ao4/csf','ao8/csf']
    rows=[]
    rng=Random(683941)
    for rep in range(7):
        rng.shuffle(modes)
        for mode in modes:
            gc.collect()
            start=perf_counter_ns()
            bank=PointGroup(p,v,width,mode) if mode.startswith('ao') else Family(p,v,width,mode)
            setup=ms(start)
            steps=[];error=0.
            for t,ref in zip(grid,refs,strict=True):
                start=perf_counter_ns()
                vals=bank.values(t,p['e']+t*offset)
                steps.append(ms(start))
                error=max(error,float(max(abs(vals-ref))))
            assert error<BUDGET
            rows.append(dict(rep=rep,mode=mode,setup=setup,steps=steps,maxError=error))
        print('field',rep+1,flush=True)
    return dict(width=width,grid=grid.tolist(),records=rows)


if __name__=='__main__':
    from argparse import ArgumentParser
    import platform,pyscf,scipy
    cli=ArgumentParser()
    cli.add_argument('task',choices=['static','field','domain'])
    task=cli.parse_args().task
    data=static_bench() if task=='static' else response_bench(task=='domain')
    runtime=dict(cpu=platform.processor(),python=platform.python_version(),numpy=np.__version__,
                 scipy=scipy.__version__,pyscf=pyscf.__version__,threads=pyscf.lib.num_threads())
    (HERE/(task+'-timing.json')).write_text(json.dumps(dict(runtime=runtime,data=data),indent=1)+'\n')
