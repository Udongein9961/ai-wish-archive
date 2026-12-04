"""Paired held-out costs for a known query horizon, including the selection call."""
import gc
import json
import platform
from hashlib import sha256
from pathlib import Path
from random import Random
from statistics import median
from time import perf_counter_ns

import pyscf
import scipy
import horizon_policy as policy
from horizon_policy import (ARTIFACT, HORIZONS, TEST_AXES, SPAN, HERE, np, grid, inputs,
                            AffineHole, FixedPencil, ClusterPencil, choose)
from pencil_checks import full, audit_blocks, fixed_cap


def trial(build, count, ts, refs, energy):
    gc.collect()
    tick = perf_counter_ns()
    route, bank = build()
    prep = (perf_counter_ns()-tick)*1e-6
    elapsed, error, prefixes = prep, 0., {}
    for i, (t, ref) in enumerate(zip(ts[:count], refs[:count], strict=True), 1):
        tick = perf_counter_ns()
        result = bank.values(t, energy)
        elapsed += (perf_counter_ns()-tick)*1e-6
        error = max(error, float(abs(result-ref).max()))
        if i in HORIZONS:
            prefixes[str(i)] = elapsed
    assert np.isfinite(error) and error < 1e-9
    return dict(route=route, prep=prep, ms=prefixes, maxError=error)


def summarize(cases, rounds):
    result = {}
    for n in HORIZONS:
        key = str(n)
        times = {}
        for mode in ['fixed','local','hole','auto','shape']:
            tag = mode+key if mode in ('auto','shape') else mode
            times[mode] = np.array([[r[tag]['ms'][key] for r in case['rounds']] for case in cases])
        paired = {m: a.sum(axis=0) for m,a in times.items()}
        candidates = ['fixed','local','hole']
        winners = [min(candidates, key=lambda m:median(times[m][i])) for i in range(len(cases))]
        routes = [c['rounds'][0]['auto'+key]['route'] for c in cases]
        assert all(len(c['rounds'])==rounds and all(r['auto'+key]['route']==routes[i] for r in c['rounds'])
                   for i,c in enumerate(cases))
        result[key] = dict(ms={k:median(v) for k,v in paired.items()},
            delta={k:median(paired['auto']-v) for k,v in paired.items() if k!='auto'},
            wins={k:int(sum(paired['auto']<v)) for k,v in paired.items() if k!='auto'},
            bestByCase=winners, autoByCase=routes, correct=sum(a==b for a,b in zip(routes,winners)),
            oracleSumCaseMedians=sum(min(median(times[m][i]) for m in candidates) for i in range(len(cases))))
    return result


def main():
    frozen = json.loads(ARTIFACT.read_bytes())
    assert sha256(Path(policy.__file__).read_bytes()).hexdigest()==frozen['policyHash']
    assert list(HORIZONS)==frozen['horizons'] and pyscf.lib.num_threads()==1
    rounds, seed = 5, 59107
    rng = Random(seed)
    ts = grid()*10
    cases, stats = {}, {}
    for label, axis in TEST_AXES.items():
        cases[label] = []
        for p, v, digest in inputs(axis):
            refs = [full(p['h']+t*v,p['g'],p['e'],p['a'],p['b']) for t in ts]
            builders = {'fixed':(lambda:('fixed',FixedPencil(p,SPAN,direction=v)),len(ts)),
                        'local':(lambda:('local',ClusterPencil(p,SPAN,direction=v)),len(ts)),
                        'hole':(lambda:('hole',AffineHole(p,direction=v)),len(ts))}
            for n in HORIZONS:
                for tag, probe in [('auto',True),('shape',False)]:
                    builders[tag+str(n)] = (lambda n=n,probe=probe:choose(frozen['records'],p,v,n,probe),n)
            samples = []
            for _ in range(rounds):
                order = list(builders)
                rng.shuffle(order)
                run = {}
                for tag in order:
                    build,count = builders[tag]
                    run[tag] = trial(build,count,ts,refs,p['e'])
                samples.append(run)
            _, local = builders['local'][0]()
            _, fixed = builders['fixed'][0]()
            cases[label].append(dict(r=p['r'], archive=digest, rounds=samples,
                localProof=audit_blocks(local), fixedProof=fixed_cap(fixed)))
            print(label,p['r'],flush=True)
        stats[label] = summarize(cases[label],rounds)
    stats['pooled'] = summarize([c for group in cases.values() for c in group],rounds)
    result = dict(trainingHash=sha256(ARTIFACT.read_bytes()).hexdigest(),seed=seed,rounds=rounds,
                  versions=[platform.processor(),platform.python_version(),np.__version__,scipy.__version__,
                            pyscf.__version__,pyscf.lib.num_threads()],cases=cases,summary=stats)
    (HERE/'horizon-results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
