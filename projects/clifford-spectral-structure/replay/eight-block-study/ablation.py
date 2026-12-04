"""Matched setup-only comparison of witness construction choices. No cached witnesses."""
from random import Random
from time import perf_counter_ns
import gc
import json
from model import HERE,inputs,np
from coverage import Certified


def main():
    p,v,_=inputs()
    options=dict(unsmoothed=dict(soft=0.,depth=5),recomputed=dict(fast=False),cached={},
                 crossingPairs=dict(crossings=True))
    rng=Random(19073)
    order=list(options)
    rows=[]
    for rep in range(5):
        rng.shuffle(order)
        for k in order:
            gc.collect()
            start=perf_counter_ns()
            bank=Certified(p,v,**options[k])
            elapsed=(perf_counter_ns()-start)*1e-6
            rows.append(dict(rep=rep,method=k,ms=elapsed,accepted=bank.accepted,bound=bank.bound,
                             calls=[s['calls'] for s in bank.sectors]))
    medians={k:float(np.median([r['ms'] for r in rows if r['method']==k])) for k in order}
    (HERE/'ablation.json').write_text(json.dumps(dict(medians=medians,records=rows),indent=1)+'\n')
    print(medians)


if __name__=='__main__':
    main()
