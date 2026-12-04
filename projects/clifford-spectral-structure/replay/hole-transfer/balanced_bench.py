"""Same input, full spectra and randomized paired query streams for all competitors."""
import json
from random import Random
from hashlib import sha256
from pathlib import Path
import platform
import scipy
import pyscf
import numpy as np
from balanced_inputs import HERE,molecular,methylene,chains
from balanced_scan import hit
from balanced_blocks import discover,certify
from h6_spin import packed
from cache_transfer import FixedPencil,ClusterPencil,fixed_cap,SPAN,grid,AffineHole
from cluster_pencil import CenterPencil
from quadratic_curve import RepairedCurve
from bench_transfer import write_trials
from dispatch_timing import timed,summary


def main():
    assert pyscf.lib.num_threads()==1
    rng=Random(62817)
    ts=grid()*10
    assert max(abs(ts))==SPAN
    groups={'development':list(molecular()),'methylene':list(methylene()),'chains':list(chains()),
            'shiftedQuadrupole':list(chains(shifted_field=True))}
    assert list(map(len,groups.values()))==[5,2,6,6]
    raw,details,stats={},{},{}
    prefixes=[1,33,129,513,2049]
    for tag,cases in groups.items():
        cohort=[]
        for name,p,source in cases:
            v=p.get('direction',p['h'])
            base=FixedPencil(p,SPAN,direction=v)
            exact=CenterPencil(p,SPAN,direction=v)
            native=fixed_cap(base)
            center=fixed_cap(exact)
            old=hit(native['sizes'],center['sizes'])
            rows={}
            for key,order,depth in [('linear',1,0),('root',2,0),('selected',2,3)]:
                _,leaves,visits=discover(p,order,depth,direction=v)
                rows[key]=dict(visits=visits,leaves=[dict(lo=r['lo'],hi=r['hi'],sizes=sorted(map(len,r['groups'])),
                                checked=certify(r),floatUpper=r['bound'],candidates=r['tried']) for r in leaves])
            methods=dict(native=lambda:packed(p,v,'native'),center=lambda:packed(p,v,'center'),
                         spin=lambda:packed(p,v,'spin'),hole=lambda:AffineHole(p,direction=v),
                         curve=lambda:RepairedCurve(p,SPAN,direction=v),
                         local=lambda:ClusterPencil(p,SPAN,direction=v),
                         selected=lambda:discover(p,2,3,direction=v)[0])
            if rows['selected']['leaves']:
                methods['sameSizes']=lambda:discover(p,2,3,batch=False,direction=v)[0]
            result=timed(methods,p,v,0.,ts,5,rng)
            raw[name]=result
            common=dict(trials=[r for r in result['trials'] if r['mode']!='sameSizes'])
            cohort.append(common)
            details[name]=dict(tag=tag,source=source,native=native,center=center,oldHit=old,routes=rows,
                               costs=summary([result],prefixes))
            print(name,'intervals',len(rows['selected']['leaves']),flush=True)
        stats[tag]=summary(cohort,prefixes)
    hold=[dict(trials=[r for r in raw[name]['trials'] if r['mode']!='sameSizes'])
          for name,row in details.items() if row['tag'] in ('methylene','chains')]
    stats['holdout']=summary(hold,prefixes)
    result=dict(seed=62817,width=SPAN,proofBudget=1e-9,rounds=5,cases=details,groups=stats,
                runtime=[platform.python_version(),np.__version__,scipy.__version__,pyscf.__version__],
                ruleHash=sha256((HERE/'balanced_blocks.py').read_bytes()).hexdigest())
    (HERE/'balanced-results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    write_trials(HERE/'balanced-times.json.gz',dict(grid=ts.tolist(),cases=raw))


if __name__=='__main__':
    main()
