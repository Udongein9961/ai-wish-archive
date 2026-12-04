"""Retest the frozen policies with specialist controls at a new quadrupole origin."""
from random import Random
import h5py
import numpy as np
import pyscf
from pyscf import gto
from scipy.linalg import eigh
from scipy.linalg.lapack import dsyevx,dsyevr
from balanced_inputs import ROOT,chains
from projector_bench import grid,axial_dipole
from projector_bernstein import Bernstein
from projector_bernstein_bench import snapshot_reference
from projector_lazy_bench import benchmark,archive
from projector_origin_bench import Lapack
from projector_response import SPAN
from projector_two_sided import Moving
from projector_two_sided_bench import inputs
from projector_interior_ritz import Interior


def origins():
    for n,p in inputs():
        if '2.5@seven-eighths' in n:
            yield n,p
    for n,p,_ in chains(True):
        if not any(x+'@' in n for x in ('2.1','2.5')):
            continue
        folder=ROOT/'orbital-scan/raw/recirq/h_8_sto-3g'/n.split('ReCirq_H8_')[1].split('@')[0]
        with h5py.File(next(folder.glob('*.hdf5'))) as f:
            xyz=f['geometry/positions'][:]
        mol=gto.M(atom=[('H',x) for x in xyz],unit='Angstrom',basis='sto-3g',verbose=0)
        pos=mol.atom_coords()
        origin=pos.mean(axis=0)+.625*(pos[1]-pos[0])
        _,q=eigh(np.load(folder/'h_core.npy'),np.load(folder/'overlap.npy'))
        with mol.with_common_orig(origin):
            rr=mol.intor('int1e_rr',comp=9)
        v=q.T@(2*rr[8]-rr[0]-rr[4])@q
        yield n.replace('@shift','@five-eighths'),dict(p,direction=(v+v.T)*.5)


def main():
    assert pyscf.lib.num_threads()==1
    seed=79106
    rng=Random(seed)
    rounds=5
    ts=grid()*10
    off=np.random.default_rng(615304).uniform(-SPAN,SPAN,193)
    raw,details={},{}
    methods=dict(subset=lambda h,v,o:Lapack(h,v,o,dsyevx),evr=lambda h,v,o:Lapack(h,v,o,dsyevr),
                 frozen=lambda h,v,o:Moving(h,v,o,3,True,True),fixed4=lambda h,v,o:Bernstein(h,v,o,4,True),
                 pod25=lambda h,v,o:Interior(h,v,o,25),snap5=snapshot_reference)
    for n,p in origins():
        raw[n],details[n]=benchmark(n,p,axial_dipole(p,n)[0],ts,off,methods,rng,rounds)
    archive('projector-bernstein-origin',ts,off,rounds,seed,raw,details)


if __name__=='__main__':
    main()

