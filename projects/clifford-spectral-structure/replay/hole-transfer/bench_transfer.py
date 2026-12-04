"""Full-spectrum transfer costs with the same nested query stream as the FeS study."""
from random import Random
import gzip
import json
import platform
from cohort import AffineHole, HERE, MomentSearch, Solver, WIDTH, cases, np
from dispatch_timing import timed,summary
import scipy
import pyscf


def grid():
    x=np.linspace(-WIDTH,WIDTH,2049)
    first=x[::4]
    return np.r_[first[::16],first[np.arange(len(first))%16!=0],x[np.arange(len(x))%4!=0]]


def write_trials(path,data):
    with gzip.open(path,'wt',encoding='utf-8') as f:
        json.dump(data,f,separators=(',',':'),allow_nan=False)


def main():
    points=grid()
    rng=Random(11703)
    rows={}
    statistics={}
    prefixes=[1,33,513,1109,2049]
    cohorts={}
    for r,group,p in cases():
        methods=dict(selected=lambda:MomentSearch(p),hole=lambda:AffineHole(p),
                     support=lambda:Solver(p,'all-parities'),dense=lambda:Solver(p,'dense'))
        data=timed(methods,p,p['h'],0.,points,5,rng)
        key=r['id']
        rows[key]=data
        statistics[key]=summary([data],prefixes)
        cohorts.setdefault(group,[]).append(data)
        print(key,flush=True)
    results=dict(cases=statistics,cohorts={k:summary(v,prefixes) for k,v in cohorts.items()},
                 runtime=[platform.processor(),platform.python_version(),np.__version__,scipy.__version__,
                          pyscf.__version__,pyscf.lib.num_threads()])
    (HERE/'costs.json').write_text(json.dumps(results,indent=2)+'\n')
    write_trials(HERE/'timings.json.gz',dict(grid=points.tolist(),cases=rows))


if __name__=='__main__':
    main()
