"""Paired cold and reused full-spectrum costs, with independent native FCI checks."""
import gc
import platform
from random import Random
from time import perf_counter_ns

from experiment import BUDGET, HERE, Solver, TARGET, WIDTH, cases, np, save, verify_sector
from study import full
import pyscf
import scipy

MODES = ('corrected','frozen','all-parities','spin','dense')


def run_case(p, grid, rng, rounds):
    refs = [full((1+t)*p['h'],p['g'],p['e'],p['a'],p['b']) for t in grid]
    trials = []
    decisions = {}
    for rep in range(rounds):
        order = list(MODES)
        rng.shuffle(order)
        for mode in order:
            gc.collect()
            start = perf_counter_ns()
            if mode=='corrected':
                bank = Solver(p,'partial',sector_check=verify_sector)
            else:
                bank = Solver(p,'partial' if mode=='frozen' else mode)
            prep = (perf_counter_ns()-start)*1e-6
            steps = []
            errors = []
            for t, ref in zip(grid,refs,strict=True):
                tick = perf_counter_ns()
                result = bank.values(t,p['e'])
                steps.append((perf_counter_ns()-tick)*1e-6)
                errors.append(float(abs(result-ref).max()))
            assert max(errors)<BUDGET
            trials.append(dict(rep=rep,mode=mode,prep=prep,steps=steps,maxError=max(errors)))
            if rep==0:
                decisions[mode] = dict(sizes=[len(h) for h,v in bank.parts],sectors=bank.logs,
                                       source=bank.source)
    return dict(trials=trials,decisions=decisions)


def costs(rows, mode):
    samples = [r for r in rows['trials'] if r['mode']==mode]
    return np.array([r['prep']+np.cumsum(r['steps']) for r in samples])


def summarize(rows, points):
    return {mode:[float(np.median(sum(costs(r,mode)[:,k-1] for r in rows))) for k in points]
            for mode in MODES}


def main():
    rng = Random(20261203)
    grid = np.linspace(-WIDTH,WIDTH,33)
    cases33 = {name:run_case(p,grid,rng,5) for name,p in cases()}
    p = next(p for name,p in cases() if name==TARGET)
    extended = np.linspace(-WIDTH,WIDTH,513)
    more = [x for j,x in enumerate(extended) if j%16]
    assert np.array_equal(grid,extended[::16])
    grid513 = np.r_[grid,more]
    target = run_case(p,grid513,rng,7)
    save('timing.json',dict(runtime=[platform.processor(),platform.python_version(),np.__version__,
                                    scipy.__version__,pyscf.__version__],grid513=grid513.tolist(),
                            cases33=cases33,target513=target))
    counts = {}
    for mode in ('frozen','corrected'):
        full_hits, partial_hits = [], []
        for name,row in cases33.items():
            entry = row['decisions'][mode]
            assert entry['source']<BUDGET
            sector = entry['sectors']
            if any(len(s['sizes'])>1 and s['route']!='rejected' for s in sector):
                partial_hits.append(name)
                if all(s['route']!='rejected' for s in sector):
                    full_hits.append(name)
        counts[mode] = dict(full=full_hits,any=partial_hits)
    paired = {}
    for mode in MODES[1:]:
        diff = costs(target,'corrected')-costs(target,mode)
        nonwinning = np.nonzero(np.median(diff,axis=0)>=0)[0]
        start = int(nonwinning[-1])+2 if nonwinning.size else 1
        paired[mode] = dict(sustainedMedianWinFrom=start if start<=len(grid513) else None,
                            winsAt513=int((diff[:,-1]<0).sum()))
    save('summary.json',dict(counts=counts,suiteFirst33=summarize(cases33.values(),[1,33]),
                             targetFirst33_129_513=summarize([target],[1,33,129,513]),
                             targetPaired=paired,maxCheckedError=max(r['maxError'] for case in
                             [*cases33.values(),target] for r in case['trials'])))


if __name__=='__main__':
    main()
