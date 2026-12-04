"""Matched cold and amortized costs for two-endpoint H8 spaces, plus off-grid checks."""
import gc
import gzip
from hashlib import sha256
import json
from random import Random
from time import perf_counter_ns
import h5py
import numpy as np
import pyscf
from pyscf import gto
from scipy.linalg import eigh
from scipy.linalg.lapack import dsyevr,dsyevx
from balanced_inputs import ROOT,chains
from projector_bench import HERE,grid,axial_dipole,reference,stats
from projector_origin_bench import Lapack,quarter_origin
from projector_transfer import half_field
from projector_endpoint_batch import Batched
from projector_response import assemble
from projector_two_sided import ENDS,INTERVALS,SPAN,Moving,Fixed,PackedFrames


def inputs():
    for n,p,_ in chains(True):
        if any(x+'@' in n for x in ('2.1','2.5')):
            yield n,p
    for _,n,p,_ in half_field():
        if any(x+'@' in n for x in ('2.1','2.5')):
            yield n,p
    yield from quarter_origin()
    for n,p,_ in chains(True):
        if not any(x+'@' in n for x in ('2.1','2.5')):
            continue
        folder=ROOT/'orbital-scan/raw/recirq/h_8_sto-3g'/n.split('ReCirq_H8_')[1].split('@')[0]
        with h5py.File(next(folder.glob('*.hdf5'))) as f:
            xyz=f['geometry/positions'][:]
        mol=gto.M(atom=[('H',x) for x in xyz],unit='Angstrom',basis='sto-3g',verbose=0)
        pos=mol.atom_coords()
        origin=pos.mean(axis=0)+.875*(pos[1]-pos[0])
        _,q=eigh(np.load(folder/'h_core.npy'),np.load(folder/'overlap.npy'))
        with mol.with_common_orig(origin):
            rr=mol.intor('int1e_rr',comp=9)
        v=q.T@(2*rr[8]-rr[0]-rr[4])@q
        yield n.replace('@shift','@seven-eighths'),dict(p,direction=(v+v.T)*.5)


class Center(PackedFrames):
    """Same packed evaluation and low-level direct fallback as the two-sided frames."""
    def __init__(self,h,v,o):
        bank=Batched(h,v,o)
        self.rows=[row[:2] if row is not None else (None,None) for row in bank.rows]
        self.proofs=bank.proofs
        self.direct=Lapack(h,v,o,dsyevx)
        self.o=o
        self.pack()


def errors(actual,ref,op=False):
    ord=2 if op else 'fro'
    return np.array([np.linalg.norm(actual[i]-ref[i],ord) for i in (0,1)]+[abs(actual[2]-ref[2])])


def main():
    assert pyscf.lib.num_threads()==1
    ts=grid()*10
    random_ts=np.random.default_rng(77108).uniform(-SPAN,SPAN,193)
    rng=Random(532071)
    cases,raw={},{}
    previous=json.loads((HERE/'projector-ritz-band.json').read_bytes())['cases']
    for name,p in inputs():
        o,_=axial_dipole(p,name)
        h,v=assemble(p)
        assert np.array_equal(h,h.T) and np.array_equal(v,v.T)
        refs=reference(p,ts,o)
        independent=reference(p,random_ts,o)
        empirical={}
        for mode,ctor in dict(pod8=lambda:Fixed(h,v,o,8,False),pod10=lambda:Fixed(h,v,o,10,False),
                              hermite5=lambda:Moving(h,v,o,2,False),hermite7=lambda:Moving(h,v,o,3,False)).items():
            model=ctor()
            invalid=[i for i,c in enumerate(model.proofs) if c is None]
            missing=[]
            bad=[]
            worst=np.zeros(3)
            node_bad=0
            for i,(t,ref) in enumerate(zip(ts,refs,strict=True)):
                if np.searchsorted(ENDS,t) in invalid:
                    missing.append(i)
                    continue
                err=errors(model.values(t),ref,True)
                assert np.isfinite(err).all()
                worst=np.maximum(worst,err)
                if max(err)>1e-6:
                    bad.append(i)
                    node_bad+=int(t==-SPAN or t in ENDS)
            empirical[mode]=dict(failures=bad,peak=worst.tolist(),missing=missing,endpointFailures=node_bad)
            if name in previous:
                orig=set(previous[name]['8']['failures'])
                empirical[mode].update(fixedVsCenter8=len(orig-set(bad)-set(missing)),newVsCenter8=len(set(bad)-orig))
        methods=dict(subset=lambda h,v,o:Lapack(h,v,o,dsyevx),evr=lambda h,v,o:Lapack(h,v,o,dsyevr),
                     center=Center,pod8=Fixed,hermite7=lambda h,v,o:Moving(h,v,o,3),
                     angle5=lambda h,v,o:Moving(h,v,o,2,True,True),angle7=lambda h,v,o:Moving(h,v,o,3,True,True))
        details,runs={},[]
        for rep in range(5):
            order=list(methods)
            rng.shuffle(order)
            run={}
            for mode in order:
                gc.collect()
                start=perf_counter_ns()
                solver=methods[mode](*assemble(p),o)
                prep=(perf_counter_ns()-start)*1e-6
                if rep==0 and hasattr(solver,'proofs'):
                    accepted=[i for i,c in enumerate(solver.proofs) if c is not None]
                    key={'angle5':'hermite5','angle7':'hermite7'}.get(mode,mode)
                    if key in empirical:
                        assert not set(np.searchsorted(ENDS,ts[empirical[key]['failures']])).intersection(accepted)
                    details[mode]=dict(accepted=accepted,fallback=sum(int(np.searchsorted(ENDS,t)) not in accepted for t in ts))
                    if mode=='pod8':
                        details[mode]['lower']=solver.lower
                    if mode in ('angle7','angle5'):
                        details[mode]['proofs']=solver.proofs
                times=[]
                worst=np.zeros(3)
                for t,r in zip(ts,refs,strict=True):
                    start=perf_counter_ns()
                    val=solver.values(t)
                    times.append((perf_counter_ns()-start)*1e-6)
                    if rep==0:
                        worst=np.maximum(worst,errors(val,r))
                run[mode]=dict(prep=prep,query=times)
                if rep==0:
                    off=np.max([errors(solver.values(t),r) for t,r in zip(random_ts,independent,strict=True)],axis=0)
                    assert max(worst)<1e-6 and max(off)<1e-6 and np.isfinite(worst+off).all()
                    details.setdefault(mode,{}).update(peak=worst.tolist(),offgrid=off.tolist())
            runs.append(run)
        raw[name]=runs
        cases[name]=dict(directionHash=sha256(p['direction'].tobytes()).hexdigest(),methods=details,
                         forced=empirical,stats=stats([runs]))
        print(name,[(m,len(d.get('accepted',[])),round(cases[name]['stats']['ms'][m][-1],1)) for m,d in details.items()],flush=True)
    files=['projector_two_sided.py','projector_angle_certificate.py','projector_two_sided_bench.py','projector_endpoint_batch.py']
    result=dict(rounds=5,orderSeed=532071,offGridSeed=77108,offGridCount=len(random_ts),
                cases=cases,hashes={f:sha256((HERE/f).read_bytes()).hexdigest() for f in files})
    (HERE/'projector-two-sided.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    with gzip.open(HERE/'projector-two-sided-times.json.gz','wt') as f:
        json.dump(dict(grid=ts.tolist(),offgrid=random_ts.tolist(),cases=raw),f,separators=(',',':'),allow_nan=False)


if __name__=='__main__':
    main()

