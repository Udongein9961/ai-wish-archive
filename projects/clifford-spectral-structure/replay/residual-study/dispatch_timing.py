"""Matched prefix costs from in-memory integrals, including the endpoint pilot."""
import gc
import platform
from random import Random
from time import perf_counter_ns
import scipy
from dispatch import BUDGET, WIDTH, np, selected_sector
from experiment import TARGET, Solver, cases, save, verify_sector
from benchmark import costs
from coverage import Certified
from model import inputs
from pointgroup import PointGroup
from study import full
import pyscf


def timed(factories,p,v,offset,grid,rounds,rng):
    scalars = p['e']+grid*offset
    refs = [full(p['h']+t*v,p['g'],e,p['a'],p['b']) for t,e in zip(grid,scalars,strict=True)]
    rows = []
    for rep in range(rounds):
        order = list(factories)
        rng.shuffle(order)
        for name in order:
            gc.collect()
            tick = perf_counter_ns()
            bank = factories[name]()
            prep = (perf_counter_ns()-tick)*1e-6
            steps = []
            error = 0.
            for t,e,ref in zip(grid,scalars,refs,strict=True):
                tick = perf_counter_ns()
                levels = bank.values(t,e)
                steps.append((perf_counter_ns()-tick)*1e-6)
                error = max(error,float(abs(levels-ref).max()))
            assert error<BUDGET
            rows.append(dict(rep=rep,mode=name,prep=prep,steps=steps,maxError=error))
    return dict(trials=rows)


def parity_methods(p):
    return dict(selected=lambda:Solver(p,'partial',sector_check=selected_sector),
                second=lambda:Solver(p,'partial',sector_check=verify_sector),
                support=lambda:Solver(p,'all-parities'),spin=lambda:Solver(p,'spin'),
                dense=lambda:Solver(p,'dense'))


def summary(batch, prefix):
    methods = sorted({r['mode'] for r in batch[0]['trials']})
    curves = {name:sum(costs(row,name) for row in batch) for name in methods}
    times = {n:[float(np.median(c[:,k-1])) for k in prefix] for n,c in curves.items()}
    pairs = {}
    for n,c in curves.items():
        if n=='selected':
            continue
        diff = curves['selected']-c
        later = np.flatnonzero(np.median(diff,axis=0)>=0)
        k = int(later[-1]+2) if len(later) else 1
        pairs[n] = dict(sustained=k if k<=diff.shape[1] else None,
                        winsFinal=int((diff[:,-1]<0).sum()))
    return dict(prefix=prefix,ms=times,pairs=pairs)


def main():
    rng = Random(28193)
    x = np.linspace(-WIDTH,WIDTH,513)
    grid = np.r_[x[::16],x[np.arange(len(x))%16!=0]]
    suite = {}
    for name,p in cases():
        suite[name] = timed(parity_methods(p),p,p['h'],0.,grid[:33],5,rng)
    p = next(p for name,p in cases() if name==TARGET)
    benzyne = timed(parity_methods(p),p,p['h'],0.,grid,7,rng)
    p,v,offset = inputs()
    modes = dict(selected=lambda:Certified(p,v,amplitude=1e-10,sector_check=selected_sector),
                 resonant=lambda:Certified(p,v,amplitude=1e-10),
                 pointGroup=lambda:PointGroup(p,v,WIDTH,'ao8/csf'))
    nitrogen = timed(modes,p,v,offset,grid,7,rng)
    save('dispatch-times.json',dict(grid=grid.tolist(),suite=suite,benzyne=benzyne,nitrogen=nitrogen,
                                   runtime=[platform.processor(),platform.python_version(),
                                            np.__version__,scipy.__version__,pyscf.__version__,pyscf.lib.num_threads()]))
    points = [1,33,45,129,513]
    save('dispatch-costs.json',dict(suite=summary(list(suite.values()),[1,33]),
                                   benzyne=summary([benzyne],points),nitrogen=summary([nitrogen],points)))


if __name__=='__main__':
    main()
