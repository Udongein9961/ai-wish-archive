"""Post-hoc repair of the extrapolation gap by recomputing only last-stage residual balls."""
from random import Random
import numpy as np
import pyscf
from projector_bench import grid
from projector_lazy_bench import benchmark,archive
from projector_refine import Refine
from projector_refine_bench import heldout
from projector_response import SPAN


def main():
    assert pyscf.lib.num_threads()==1
    seed=36091
    ts=grid()*10
    off=np.random.default_rng(62543).uniform(-SPAN,SPAN,193)
    n,p,o=next(z for z in heldout(17/16,'seventeen-sixteenths') if '2.5@' in z[0])
    methods=dict(subset=lambda h,v,o:Refine(h,v,o,4,18,reuse=True,weyl=True),
                 polished=lambda h,v,o:Refine(h,v,o,4,18,reuse=True,weyl=True,polish=True))
    runs,card=benchmark(n,p,o,ts,off,methods,Random(seed),3)
    card['baseline']='unpolished dual-bound model at the frozen level limit'
    archive('projector-refine-polish',ts,off,3,seed,{n:runs},{n:card})


if __name__=='__main__':
    main()

