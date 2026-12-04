"""Equal-node uniform control, angle-only ablation, and an extrapolating field."""
from random import Random
import numpy as np
import pyscf
from scipy.linalg.lapack import dsyevx
from projector_bench import grid
from projector_lazy_bench import benchmark,archive
from projector_response import SPAN
from projector_refine import Refine
from projector_refine_bench import fields,heldout
from projector_origin_bench import Lapack


def main():
    assert pyscf.lib.num_threads()==1
    seed=14790
    rng=Random(seed)
    ts=grid()*10
    off=np.random.default_rng(41865).uniform(-SPAN,SPAN,193)
    results,raw={},{}
    methods=dict(subset=lambda h,v,o:Lapack(h,v,o,dsyevx),
                 uniform=lambda h,v,o:Refine(h,v,o,8,0,reuse=True,weyl=True),
                 deep=lambda h,v,o:Refine(h,v,o,4,4,reuse=True),
                 angleOnly=lambda h,v,o:Refine(h,v,o,4,18,reuse=True),
                 combined=lambda h,v,o:Refine(h,v,o,4,18,reuse=True,weyl=True))
    for n,p,o in [*fields(),*heldout(17/16,'seventeen-sixteenths')]:
        if '2.5@' in n:
            raw[n],results[n]=benchmark(n,p,o,ts,off,methods,rng,3)
    archive('projector-refine-control',ts,off,3,seed,raw,results)


if __name__=='__main__':
    main()

