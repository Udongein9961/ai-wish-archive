"""Frozen Bernstein fallback policy, public molecular transfer and dedicated controls."""
from hashlib import sha256
from random import Random
import numpy as np
import pyscf
from scipy.linalg.lapack import dsyevx,dsyevr
from balanced_inputs import molecular
from projector_bench import axial_dipole,grid
from projector_lazy_bench import benchmark,archive
from projector_bernstein import Bernstein
from projector_origin_bench import Lapack
from projector_response import SPAN,Continuation,probe
from projector_two_sided import Moving
from projector_two_sided_bench import inputs
from projector_transfer import Snapshots
from projector_fast_audit import check_model


def cases():
    for n,p in inputs():
        if '@seven-eighths' in n:
            yield n,p,axial_dipole(p,n)[0],{'archive':'ReCirq'}
    for n,p,src in molecular():
        yield n,p,probe(p),dict(src,archive='BenchmarkQC')


def snapshot_reference(h,v,o):
    solver=Snapshots(h,v,o)
    check_model(solver)
    return solver


def main():
    assert pyscf.lib.num_threads()==1
    rounds=5
    seed=49067
    rng=Random(seed)
    ts=grid()*10
    off=np.random.default_rng(70421).uniform(-SPAN,SPAN,193)
    raw,details={},{}
    for name,p,o,src in cases():
        methods=dict(subset=lambda h,v,o:Lapack(h,v,o,dsyevx),evr=lambda h,v,o:Lapack(h,v,o,dsyevr),
                     ec3=Continuation,frozen=lambda h,v,o:Moving(h,v,o,3,True,True),
                     fixed4=lambda h,v,o:Bernstein(h,v,o,4,True),
                     coarse4=lambda h,v,o:Bernstein(h,v,o,4,True,True))
        if src['archive']=='ReCirq':
            methods['ball4']=lambda h,v,o:Bernstein(h,v,o,4)
        else:
            methods['snap5']=snapshot_reference
        raw[name],details[name]=benchmark(name,p,o,ts,off,methods,rng,rounds,('ec3',))
        details[name].update(source=src,directionHash=sha256(p.get('direction',p['h']).tobytes()).hexdigest())
    archive('projector-bernstein',ts,off,rounds,seed,raw,details)


if __name__=='__main__':
    main()

