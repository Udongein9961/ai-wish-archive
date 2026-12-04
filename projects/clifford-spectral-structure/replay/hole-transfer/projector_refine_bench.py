"""Frozen-cost comparison for selective child training, including a new axial field."""
from hashlib import sha256
import json
from random import Random
import h5py
import numpy as np
import pyscf
from pyscf import gto
from scipy.linalg import eigh
from scipy.linalg.lapack import dsyevx,dsyevr
from balanced_inputs import ROOT,chains
from inputs import records
from projector_bench import HERE,grid,axial_dipole
from projector_lazy_bench import benchmark,archive
from projector_bernstein import Bernstein
from projector_bernstein_bench import snapshot_reference
from projector_origin_bench import Lapack
from projector_response import SPAN,probe
from projector_two_sided_bench import inputs
from projector_refine import Refine


def fields():
    for n,p in inputs():
        if '2.5@seven-eighths' in n:
            yield n,p,axial_dipole(p,n)[0]
    yield from heldout()


def heldout(ratio=13/16,label='thirteen-sixteenths'):
    for n,p,_ in chains(True):
        if not any(x+'@' in n for x in ('2.1','2.5')):
            continue
        folder=ROOT/'orbital-scan/raw/recirq/h_8_sto-3g'/n.split('ReCirq_H8_')[1].split('@')[0]
        with h5py.File(next(folder.glob('*.hdf5'))) as f:
            xyz=f['geometry/positions'][:]
        mol=gto.M(atom=[('H',x) for x in xyz],unit='Angstrom',basis='sto-3g',verbose=0)
        pos=mol.atom_coords()
        origin=pos.mean(axis=0)+ratio*(pos[1]-pos[0])
        _,q=eigh(np.load(folder/'h_core.npy'),np.load(folder/'overlap.npy'))
        with mol.with_common_orig(origin):
            rr=mol.intor('int1e_rr',comp=9)
        v=q.T@(2*rr[8]-rr[0]-rr[4])@q
        name=n.replace('@shift','@'+label)
        p=dict(p,direction=(v+v.T)*.5)
        yield name,p,axial_dipole(p,name)[0]


def external():
    names=('molvqe21_n2_equi_cc_pvtz_0','fe2s2_chan30e20o_historical_rhf_cas6e6o_point0')
    for row,path,_ in records():
        if row['id'] in names:
            with np.load(path,allow_pickle=False) as f:
                p=dict(h=f['one_body_integrals'],g=f['two_body_integrals'],e=f['core_constant'].item(),a=5,b=1)
            assert len(p['h'])==6
            yield row['id'],p,probe(p)


def main():
    assert pyscf.lib.num_threads()==1
    rounds,seed=5,38193
    rng=Random(seed)
    ts=grid()*10
    off=np.random.default_rng(40315).uniform(-SPAN,SPAN,193)
    raw,detail={},{}
    for n,p,o in [*fields(),*external()]:
        methods=dict(subset=lambda h,v,o:Lapack(h,v,o,dsyevx),evr=lambda h,v,o:Lapack(h,v,o,dsyevr),
                     fixed=lambda h,v,o:Bernstein(h,v,o,4,True),snap5=snapshot_reference,
                     economical=lambda h,v,o:Refine(h,v,o,4,2,False,True),
                     medium=lambda h,v,o:Refine(h,v,o,4,3,False,True),
                     deep=lambda h,v,o:Refine(h,v,o,4,4,False,True))
        if '@seven-eighths' in n:
            methods.update(one=lambda h,v,o:Refine(h,v,o,6,1),inherit=lambda h,v,o:Refine(h,v,o,6,1,True),
                           two=lambda h,v,o:Refine(h,v,o,6,2))
        raw[n],detail[n]=benchmark(n,p,o,ts,off,methods,rng,rounds)
        detail[n]['directionHash']=sha256(p.get('direction',p['h']).tobytes()).hexdigest()
    assert len(detail)==5
    archive('projector-refine',ts,off,rounds,seed,raw,detail)


if __name__=='__main__':
    main()

