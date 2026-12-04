"""Held-out quadrupole origin and low-level LAPACK controls for frozen endpoint models."""
import gc
import gzip
import json
from bisect import bisect_left
from hashlib import sha256
from random import Random
from time import perf_counter_ns
import h5py
import numpy as np
import pyscf
from pyscf import gto
from scipy.linalg import eigh
from scipy.linalg.lapack import dsyevr,dsyevx,dsyevr_lwork,dsyevx_lwork
from balanced_inputs import ROOT,chains
from projector_bench import HERE,grid,axial_dipole,reference,stats
from projector_response import assemble,Direct,output
from projector_endpoint_batch import Batched
from projector_transfer import half_field
from projector_reuse_bench import frozen_failures


def quarter_origin():
    for name,p,_ in chains(True):
        if not any(d+'@' in name for d in ('2.1','2.5')):
            continue
        folder=ROOT/'orbital-scan/raw/recirq/h_8_sto-3g'/name.split('ReCirq_H8_')[1].split('@')[0]
        with h5py.File(next(folder.glob('*.hdf5'))) as f:
            xyz=f['geometry/positions'][:]
        mol=gto.M(atom=[('H',x) for x in xyz],unit='Angstrom',basis='sto-3g',verbose=0)
        pos=mol.atom_coords()
        origin=pos.mean(axis=0)+.75*(pos[1]-pos[0])
        _,q=eigh(np.load(folder/'h_core.npy'),np.load(folder/'overlap.npy'))
        with mol.with_common_orig(origin):
            rr=mol.intor('int1e_rr',comp=9)
        v=q.T@(2*rr[8]-rr[0]-rr[4])@q
        yield name.replace('@shift','@three-quarter'),dict(p,direction=(v+v.T)*.5)


class Lapack(Direct):
    def __init__(self,h,v,o,driver):
        super().__init__(h,v,o)
        self.fn=driver
        n=len(h)
        if driver==dsyevr:
            work,ints,info=dsyevr_lwork(n,lower=1)
            self.options=dict(lwork=int(work),liwork=ints)
        else:
            work,info=dsyevx_lwork(n,lower=1)
            self.options=dict(lwork=int(work))
        assert info==0

    def values(self,t):
        # For symmetric row-major data the transpose is a Fortran-contiguous view.
        a=(self.h+t*self.v).T
        assert a.flags.f_contiguous
        _,u,m,_,info=self.fn(a,range=b'I',il=1,iu=5,lower=1,overwrite_a=1,**self.options)
        assert m==5 and info==0
        return output(u[:,:1],u[:,1:5],self.o)


def main():
    assert pyscf.lib.num_threads()==1
    ts=grid()*10
    rng=Random(72841)
    items=[(n,p) for _,n,p,_ in half_field() if '2.1@' in n]+list(quarter_origin())
    raw,cards={},{}
    for n,p in items:
        o,_=axial_dipole(p,n)
        refs=reference(p,ts,o)
        failures,peaks,digest=frozen_failures(*assemble(p),o,ts,refs)
        methods=dict(subset=lambda h,v,o:Lapack(h,v,o,dsyevx),dsyevr=lambda h,v,o:Lapack(h,v,o,dsyevr),
                     batch=Batched,repair=lambda h,v,o:Batched(h,v,o,True))
        runs,results=[],{}
        for rep in range(7):
            order=list(methods)
            rng.shuffle(order)
            run={}
            for mode in order:
                gc.collect()
                start=perf_counter_ns()
                solver=methods[mode](*assemble(p),o)
                prep=(perf_counter_ns()-start)*1e-6
                steps=[]
                worst=np.zeros(3)
                for t,ref in zip(ts,refs,strict=True):
                    start=perf_counter_ns()
                    a,b,s=solver.values(t)
                    steps.append((perf_counter_ns()-start)*1e-6)
                    if rep==0:
                        worst=np.maximum(worst,[np.linalg.norm(a-ref[0]),np.linalg.norm(b-ref[1]),abs(s-ref[2])])
                assert max(worst)<1e-6 and np.isfinite(worst).all()
                run[mode]=dict(prep=prep,query=steps)
                if rep==0:
                    results[mode]=dict(peak=worst.tolist())
                    if hasattr(solver,'proofs'):
                        acc=[i for i,c in enumerate(solver.proofs) if c is not None]
                        assert solver.digest.hexdigest()==digest
                        assert not set(acc).intersection(j for _,j in failures)
                        results[mode].update(accepted=acc,certificates=solver.proofs,
                                             fallbackQueries=sum(bisect_left(solver.ends,t) not in acc for t in ts))
            runs.append(run)
        raw[n]=runs
        cards[n]=dict(directionHash=sha256(p['direction'].tobytes()).hexdigest(),modelHash=digest,
                      methods=results,forcedFailures=failures,forcedPeakByLeaf=peaks,stats=stats([runs]))
        print(n,[(m,len(results[m].get('accepted',[])),round(a[-1],2))
                 for m,a in cards[n]['stats']['ms'].items()],flush=True)
    with gzip.open(HERE/'projector-origin-times.json.gz','wt') as f:
        json.dump(dict(grid=ts.tolist(),cases=raw),f,separators=(',',':'),allow_nan=False)
    (HERE/'projector-origin.json').write_text(json.dumps(dict(rounds=7,seed=72841,
        subset='low-level dsyevx with queried workspace',cases=cards),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()

