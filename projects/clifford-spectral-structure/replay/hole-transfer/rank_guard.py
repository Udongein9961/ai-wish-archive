"""A changed observable requires an explicit new request before invoking its trainer."""
import numpy as np
from rank_crossing import crossing_proofs
from rank_partition import Screen


def before_training(h,v,requests,train,deep=False):
    requested=tuple(requests)
    if not requested or not all(isinstance(k,int) and 0<k<len(h) for k in requested):
        raise ValueError('requested cuts must be interior integer ranks')
    screen=Screen(h,v)
    crossings=None
    ranks={}
    for target in requested:
        for k in range(target,len(h)):
            result=screen.cut(k)
            if result['status']=='unknown':
                if crossings is None:
                    supported=all(abs(a).max()<2**30 and np.array_equal(a,np.rint(a)) for a in (h,v))
                    crossings=crossing_proofs(h,v) if supported else []
                witnesses=[w for w in crossings if w['k']==k]
                if witnesses:
                    result.update(status='crossing',crossings=witnesses)
                elif deep and screen.max_depth<16:
                    screen.max_depth=16
                    del screen.results[k]
                    result=screen.cut(k)
            if result['status'] not in ('crossing','fragile'):
                ranks[target]=k if result['status']=='separated' else None
                break
        else:
            ranks[target]=None
    cert=dict(ranks=ranks,cuts=screen.results,witnesses=screen.witnesses,nodes=len(screen.charts),
              eps=str(screen.eps))
    return cert,train() if all(k==v for k,v in ranks.items()) else None
