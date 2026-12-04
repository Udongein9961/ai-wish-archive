"""Matched complete projectors and normalized transition strengths, with gap audits."""
import gc
import gzip
import json
import platform
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from random import Random
from time import perf_counter_ns

import h5py
import numpy as np
import pyscf
import scipy
from pyscf import fci,gto
from scipy.linalg import eigh
from balanced_inputs import HERE,ROOT,molecular,methylene,chains
from cache_transfer import grid,FixedPencil
from projector_response import (SPAN,BUDGET,Direct,Continuation,Lifted,Frames,
                                assemble,probe,matrix,output)


def axial_dipole(p,name):
    part=name.split('ReCirq_H8_')[1].split('@')[0]
    folder=ROOT/'orbital-scan/raw/recirq/h_8_sto-3g'/part
    s,h=[np.load(folder/(k+'.npy'),allow_pickle=False) for k in ('overlap','h_core')]
    _,c=eigh(h,s)
    assert np.array_equal(p['h'],c.T@h@c)
    with h5py.File(next(folder.glob('*.hdf5'))) as z:
        xyz=z['geometry/positions'][:]
    mol=gto.M(atom=[('H',x) for x in xyz],unit='Angstrom',basis='sto-3g',verbose=0)
    with mol.with_common_orig(mol.atom_coords().mean(axis=0)):
        op=-c.T@mol.intor('int1e_r',comp=3)[2]@c
    dip=matrix(p,(op+op.T)*.5,np.zeros_like(p['g']))
    # Exact power-of-two scaling. Check the operator norm bound by exact row sums.
    divisor=2**int(np.ceil(np.log2(np.max(np.sum(abs(dip),axis=1)))))
    normalized=dip/divisor
    assert max(sum(abs(F(v)) for v in row) for row in normalized)<=1
    return normalized,divisor


class Native:
    def __init__(self,p,o):
        f=FixedPencil(p,SPAN,direction=p.get('direction',p['h']))
        self.o,self.groups=o,f.groups
        self.parts=[(f.h[np.ix_(g,g)],f.v[np.ix_(g,g)]) for g in f.groups]

    def values(self,t):
        vals,vs=[],[]
        for h,v in self.parts:
            d,u=eigh(h+t*v,subset_by_index=(0,min(4,len(h)-1)),driver='evr',check_finite=False)
            vals.append(d)
            vs.append(u)
        if len(vs)==1:
            y=vs[0]
        else:
            ids=np.argsort(np.concatenate(vals))[:5]
            y=np.zeros((sum(map(len,self.groups)),5))
            start=0
            for g,u in zip(self.groups,vs,strict=True):
                where=np.flatnonzero((ids>=start)&(ids<start+u.shape[1]))
                y[np.ix_(g,where)]=u[:,ids[where]-start]
                start+=u.shape[1]
        return output(y[:,:1],y[:,1:],self.o)


def cases():
    for name,p,src in molecular():
        if name.startswith('c2_'):
            yield 'C2',name,p,src
    for case in methylene():
        yield 'CH2',*case
    for case in chains(True):
        yield 'H8field',*case


def reference(p,ts,o):
    n=len(p['h'])
    v=p.get('direction',p['h'])
    out=[]
    for t in ts:
        _,a=fci.direct_spin1.pspace(p['h']+t*v,p['g'],n,(p['a'],p['b']),np=n*n)
        u=np.linalg.eigh(a)[1]
        out.append(output(u[:,:1],u[:,1:5],o))
    return out


def stats(raw):
    prefixes=[1,33,129,513,2049]
    costs={}
    for name in raw[0][0]:
        costs[name]=sum(np.array([r[name]['prep']+np.cumsum(r[name]['query']) for r in case])
                        for case in raw)
    totals={name:[float(np.median(v[:,k-1])) for k in prefixes] for name,v in costs.items()}
    pairs={}
    for name,v in costs.items():
        delta=v-costs['subset']
        later=np.flatnonzero(np.median(delta,axis=0)>=0)
        k=int(later[-1]+2) if later.size else 1
        pairs[name]=dict(sustained=k if k<=2049 else None,wins=int(sum(delta[:,-1]<0)))
    return dict(prefixes=prefixes,ms=totals,vsSubset=pairs)


def main():
    assert pyscf.lib.num_threads()==1
    rng=Random(41851)
    ts=grid()*10
    details,raw={},{}
    for tag,name,p,src in cases():
        o,scale=(axial_dipole(p,name) if tag=='H8field' else (probe(p),2))
        # The probe and parameter sequence are identical for every method.
        refs=reference(p,ts,o)
        builders=dict(full=lambda:Direct(*assemble(p),o,False),subset=lambda:Direct(*assemble(p),o),
                      native=lambda:Native(p,o),old=lambda:Lifted(p,o),
                      ec3=lambda:Continuation(*assemble(p),o),
                      interp=lambda:Frames(*assemble(p),o,'interp'),
                      graph2=lambda:Frames(*assemble(p),o,2),graph4=lambda:Frames(*assemble(p),o,4,6))
        peaks={m:np.zeros(3) for m in builders}
        runs=[]
        for rep in range(5):
            order=list(builders)
            rng.shuffle(order)
            run={}
            for m in order:
                gc.collect()
                start=perf_counter_ns()
                model=builders[m]()
                prep=(perf_counter_ns()-start)*1e-6
                steps=[]
                for t,ref in zip(ts,refs,strict=True):
                    start=perf_counter_ns()
                    a,b,strength=model.values(t)
                    steps.append((perf_counter_ns()-start)*1e-6)
                    if rep==0:
                        # Frobenius error also upper-bounds the operator-norm error.
                        err=[np.linalg.norm(a-ref[0]),np.linalg.norm(b-ref[1]),abs(strength-ref[2])]
                        assert np.isfinite(err).all()
                        peaks[m]=np.maximum(peaks[m],err)
                run[m]=dict(prep=prep,query=steps)
            runs.append(run)
        raw[name]=runs
        audits={}
        for m in ('old','interp','graph2','graph4'):
            model=builders[m]()
            start=perf_counter_ns()
            caps=model.audit()
            elapsed=(perf_counter_ns()-start)*1e-6
            pairs=list(zip([-SPAN]+model.ends[:-1],model.ends,strict=True))
            assert all(a<b for a,b in pairs) and pairs[-1][1]==SPAN and len(caps)==len(pairs)
            audits[m]=dict(intervals=pairs,bounds=caps,auditMs=elapsed,
                fraction=sum(b-a for (a,b),c in zip(pairs,caps,strict=True) if c is not None)/(2*SPAN))
        assert all(max(e)<BUDGET for m,e in peaks.items() if m!='ec3')
        details[name]=dict(group=tag,source=src,probeDivisor=scale,exact=audits,
            empiricalMax={m:v.tolist() for m,v in peaks.items()},
            strengthRange=[float(f(x[2] for x in refs)) for f in (min,max)],stats=stats([runs]))
        print(tag,name,'graph4',round(audits['graph4']['fraction'],3),'EC error',max(peaks['ec3']),flush=True)
    groups={tag:stats([raw[k] for k,c in details.items() if c['group']==tag]) for tag in ('C2','CH2','H8field')}
    record=dict(seed=41851,rounds=5,cases=details,groups=groups,projectorBudget=BUDGET,
                versions=[platform.python_version(),np.__version__,scipy.__version__,pyscf.__version__],
                hashes={k:sha256((HERE/k).read_bytes()).hexdigest() for k in
                        ('projector_response.py','balanced_blocks.py','projector_bench.py')})
    (HERE/'projector-results.json').write_text(json.dumps(record,indent=2,allow_nan=False)+'\n')
    with gzip.open(HERE/'projector-times.json.gz','wt') as f:
        json.dump(dict(grid=ts.tolist(),cases=raw),f,separators=(',',':'),allow_nan=False)


if __name__=='__main__':
    main()
