"""End-to-end timings from resident native data to ordered full spectra."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key] = '1'

import json
import platform
import random
import subprocess
from statistics import median
from time import perf_counter_ns

import numpy as np
import scipy
import pywt
from scipy.sparse.csgraph import connected_components
from corpus import HERE, GAINS, cases, features, oracle_parts, digest
from routes import (native, specialized, chemical, new_route, block_solver,
                    certified_groups, orbit_plan)
from screen import Worker, check


def check_lock():
    for name,expected in json.loads((HERE/'locked.json').read_text())['sources'].items():
        assert digest(HERE/name)==expected, name


def floating_ed(case):
    (d,b),_,_ = chemical(case,False)
    scale = max(1.,float(np.max(abs(d))),float(np.max(abs(b))))
    mask = abs(b)>2**-42*scale/len(b)
    count,ids = connected_components(mask,directed=False)
    groups = [np.flatnonzero(ids==j) for j in range(count)]
    cut = np.where(ids[:,None]!=ids,abs(b),0.)
    # Butterfly roundoff: each source coefficient contributes to exactly one
    # entry per row and passes through at most n additions.
    eps = np.finfo(float).eps
    err = cut.sum(1).max() + 2*case['n']*eps*sum(map(abs,case['terms'].values()))
    if err > 2**-32*scale:
        groups = [np.arange(len(b))]
    return block_solver((d,b),groups)


def standard(case):
    if case['domain']=='chem' and case['n']>=6:
        return floating_ed(case)
    return specialized(case)


def run_case(case,worker,rng):
    a,b = oracle_parts(case)
    ref = np.stack([np.sort(np.linalg.svd(x*a+y*b,compute_uv=False)) for x,y in GAINS])
    _,meta = new_route(case)
    methods = {'domain':lambda:standard(case),'discovered':lambda:new_route(case)[0],
               'strict':lambda:new_route(case,False)[0]}
    if case['domain']=='chem':
        parts,numer,den = chemical(case,True)
        # Privileged sector labels supplied to known-sector ED with zero discovery cost.
        groups,_,_ = certified_groups(parts,numer,den,True)
        methods.update(dense_evd=lambda:specialized(case),
                       dense_evr=lambda:specialized(case,driver='evr'),
                       native_blocks=lambda:floating_ed(case),
                       known_sectors=lambda:specialized(case,groups=groups))
    else:
        methods['native_polyphase'] = lambda:specialized(case,force_fft=True)

    timings = {}
    for count in (1,16):
        gains = GAINS[:count]
        def run(name):
            details = None
            if name=='frozen':
                start = perf_counter_ns()
                labels,c0,c1 = features(case,count!=1)
                t = perf_counter_ns()
                response = worker.run(case['n'],labels,c0,c1,gains)
                details = dict(convertMs=(t-start)/1e6, workerWallMs=(perf_counter_ns()-t)/1e6,
                               engineMs=response['ms'],terms=len(labels),hit=response['spectra'] is not None)
                if details['hit']:
                    return np.array(response['spectra']),details
                solve = standard(case)
            else:
                solve = methods[name]()
            return np.stack([solve(x,y) for x,y in gains]),details
        names = [*methods,'frozen']
        raw = {}
        for name in names:
            out,details = run(name)
            err = check(out,ref[:count])
            start = perf_counter_ns()
            run(name)
            duration = max(1,perf_counter_ns()-start)
            batch = max(1,min(64,int(1_500_000/duration)))
            raw[name] = dict(batch=batch,samples=[],error=err)
            if details:
                raw[name]['stages'] = []
        for _ in range(7):
            rng.shuffle(names)
            for name in names:
                batch = raw[name]['batch']
                start = perf_counter_ns()
                for _ in range(batch):
                    out,details = run(name)
                elapsed = (perf_counter_ns()-start)/1e6/batch
                raw[name]['samples'].append(elapsed)
                if details:
                    raw[name]['stages'].append(details)
        for method in raw.values():
            method['medianMs'] = median(method['samples'])
        timings[str(count)] = raw
    return dict(name=case['name'],domain=case['domain'],split=case['split'],n=case['n'],meta=meta,
                timings=timings)


def controls():
    s = next(s for s in cases()[0] if s['name']=='db2')
    parts,_,_ = native(s,True)
    order = np.random.default_rng(871).permutation(len(parts[0]))
    permuted = tuple(a[order] for a in parts)
    solve,step = orbit_plan(permuted)
    errs = [check(solve(x,y),np.sort(np.linalg.svd(x*permuted[0]+y*permuted[1],compute_uv=False)))
            for x,y in GAINS]
    damaged = tuple(a.copy() for a in permuted)
    damaged[0][0,0] += 2**-40
    assert orbit_plan(damaged) is None
    # 2x2 example with a nonzero, rational, tiny off-diagonal.
    den = 2**52
    nums = np.array([[den,1],[1,den]],dtype=object)
    d,o = np.eye(2),np.array([[0.,1/den],[1/den,0.]])
    groups,bound,strict = certified_groups((d,o),nums,den,True)
    assert len(groups)==2 and len(strict)==1 and 1/den <= bound < 1.01/den
    return dict(rowPermutationStep=step,permutationError=max(errs),oneChangedEntryRejected=True,
                tinyNonzero=1/den,strictBlocks=len(strict),approximateBlocks=len(groups),
                upperBound=bound)


if __name__=='__main__':
    check_lock()
    data,excluded = cases()
    rng = random.Random(20261202)
    run_order = data.copy()
    rng.shuffle(run_order)
    result = dict(environment=dict(python=platform.python_version(),numpy=np.__version__,
                  scipy=scipy.__version__,pywt=pywt.__version__,platform=platform.platform(),
                  node=subprocess.check_output(['node','--version'],text=True).strip(),threads=1,
                  cpu=os.environ.get('PROCESSOR_IDENTIFIER'),lapack=np.show_config(mode='dicts')['Build Dependencies']['lapack']['version']),
                  locked=digest(HERE/'locked.json'),protocol=digest(HERE/'protocol.md'),
                  rounds=7,orderSeed=20261202,gains=GAINS,excluded=excluded,controls=controls(),rows=[])
    with Worker() as worker:
        for case in run_order:
            row = run_case(case,worker,rng)
            result['rows'].append(row)
            print(row['name'],row['meta'],flush=True)
    (HERE/'costs.json').write_text(json.dumps(result,indent=2)+'\n')
