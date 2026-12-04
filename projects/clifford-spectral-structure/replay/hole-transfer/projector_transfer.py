"""Equal-degree, equal-depth comparison with aligned snapshot interpolation."""
import gc
import gzip
import json
from fractions import Fraction as F
from random import Random
from time import perf_counter_ns
import h5py
import numpy as np
from pyscf import gto
from scipy.linalg import eigh
from projector_bench import cases,axial_dipole,reference,stats
from projector_response import (BUDGET,SPAN,CLUSTERS,Frames,Direct,output,root_anchor,
                                test_bounds,assemble,probe,low)
from balanced_inputs import ROOT,HERE,chains
from cache_transfer import grid


ABSCISSA=np.array([-1.,-.5,0.,.5,1.])
INV=np.linalg.inv(np.polynomial.polynomial.polyvander(ABSCISSA,4))


class Snapshots(Frames):
    def __init__(self,h,v,o,max_depth=6):
        Direct.__init__(self,h,v,o)
        self.ends,self.rows=[],[]
        nodes={}
        def node(t):
            if t not in nodes:
                nodes[t]=np.linalg.eigh(h+t*v)
            return nodes[t]
        def visit(lo,hi,depth):
            mid,width=(hi+lo)*.5,(hi-lo)*.5
            a=root_anchor(h,v,mid,width)
            nodes[mid]=(a['d'],a['u'])
            ts=(lo,(lo+mid)*.5,mid,(mid+hi)*.5,hi)
            models=[]
            for sl in CLUSTERS:
                ys,bs=[],[]
                for j,t in enumerate(ts):
                    d,u=node(t)
                    q=u[:,sl]
                    rot=np.eye(q.shape[1])
                    if j!=2:
                        l,_,r=np.linalg.svd(q.T@a['u'][:,sl],full_matrices=False)
                        rot=l@r
                    ys.append(q@rot)
                    b=rot.T@(d[sl,None]*rot)
                    bs.append(b-(t-mid)*a['shift']*np.eye(len(b)))
                # Subtract the center first to avoid cancellation of constant terms.
                def coefficients(arr):
                    return [arr[2],*np.tensordot(INV[1:],np.array(arr)-arr[2],axes=1)]
                models.append((coefficients(ys),coefficients(bs)))
            caps=test_bounds(a,models,False)
            if caps is not None and max(caps)<BUDGET*.8:
                row=(a,models,lo,hi)
            elif depth<max_depth:
                visit(lo,mid,depth+1)
                visit(mid,hi,depth+1)
                return
            else:
                row=None
            self.rows.append(row)
            self.ends.append(hi)
        visit(-SPAN,SPAN,0)


class LocalEC(Direct):
    def __init__(self,h,v,o):
        super().__init__(h,v,o)
        ends=np.linspace(-SPAN,SPAN,17)
        snapshots=[low(h+t*v) for t in ends]
        self.edges=ends[2::2]
        self.cells=[]
        for j in range(0,16,2):
            u,s,_=np.linalg.svd(np.column_stack(snapshots[j:j+3]),full_matrices=False)
            u=u[:,s>s[0]*1e-12]
            self.cells.append((u,u.T@(h@u),u.T@(v@u)))

    def values(self,t):
        u,h,v=self.cells[int(np.searchsorted(self.edges,t))]
        y=u@np.linalg.eigh(h+t*v)[1][:,:5]
        return output(y[:,:1],y[:,1:],self.o)


def half_field():
    for name,p,src in chains(True):
        folder=ROOT/'orbital-scan/raw/recirq/h_8_sto-3g'/name.split('ReCirq_H8_')[1].split('@')[0]
        with h5py.File(next(folder.glob('*.hdf5'))) as f:
            xyz=f['geometry/positions'][:]
        mol=gto.M(atom=[('H',x) for x in xyz],unit='Angstrom',basis='sto-3g',verbose=0)
        pos=mol.atom_coords()
        origin=pos.mean(axis=0)+.5*(pos[1]-pos[0])
        _,q=eigh(np.load(folder/'h_core.npy'),np.load(folder/'overlap.npy'))
        with mol.with_common_orig(origin):
            rr=mol.intor('int1e_rr',comp=9)
        v=q.T@(2*rr[8]-rr[0]-rr[4])@q
        yield 'H8half',name.replace('@shift','@half'),dict(p,direction=(v+v.T)*.5),dict(src,originBohr=origin.tolist())


def main():
    ts=grid()*10
    rng=Random(97523)
    raw,details={},{}
    for tag,name,p,src in [*cases(),*half_field()]:
        o,scale=axial_dipole(p,name) if tag.startswith('H8') else (probe(p),2)
        ref=reference(p,ts,o)
        builds=dict(subset=lambda:Direct(*assemble(p),o),graph4=lambda:Frames(*assemble(p),o,4,6),
                    snapshots4=lambda:Snapshots(*assemble(p),o),localEC=lambda:LocalEC(*assemble(p),o))
        runs=[]
        diagnostics={}
        cached={}
        for rep in range(3):
            order=list(builds)
            rng.shuffle(order)
            run={}
            for m in order:
                gc.collect()
                start=perf_counter_ns()
                bank=builds[m]()
                prep=(perf_counter_ns()-start)*1e-6
                steps=[]
                peak=np.zeros(3)
                for t,truth in zip(ts,ref,strict=True):
                    start=perf_counter_ns()
                    a,b,s=bank.values(t)
                    steps.append((perf_counter_ns()-start)*1e-6)
                    if rep==0:
                        err=[np.linalg.norm(a-truth[0]),np.linalg.norm(b-truth[1]),abs(s-truth[2])]
                        assert np.isfinite(err).all()
                        peak=np.maximum(peak,err)
                run[m]=dict(prep=prep,query=steps)
                if rep==0:
                    diagnostics[m]=dict(empirical=peak.tolist())
                    if m in ('graph4','snapshots4'):
                        cached[m]=bank
                    if m!='localEC':
                        assert max(peak)<BUDGET
            runs.append(run)
        for m,bank in cached.items():
            start=perf_counter_ns()
            caps=bank.audit()
            elapsed=(perf_counter_ns()-start)*1e-6
            pairs=list(zip([-SPAN]+bank.ends[:-1],bank.ends,strict=True))
            assert all(l<r for l,r in pairs) and pairs[-1][1]==SPAN
            coverage=sum(r-l for (l,r),c in zip(pairs,caps,strict=True) if c is not None)/(2*SPAN)
            diagnostics[m].update(bounds=caps,intervals=pairs,fraction=coverage,auditMs=elapsed)
        details[name]=dict(tag=tag,source=src,scale=scale,checks=diagnostics,stats=stats([runs]))
        raw[name]=runs
        print(tag,name,round(diagnostics['graph4']['fraction'],3),round(diagnostics['snapshots4']['fraction'],3),flush=True)
    groups={g:stats([raw[n] for n,d in details.items() if d['tag']==g])
            for g in ('C2','CH2','H8field','H8half')}
    (HERE/'projector-transfer.json').write_text(json.dumps(dict(cases=details,groups=groups,
                    seed=97523,rounds=3),indent=2,allow_nan=False)+'\n')
    with gzip.open(HERE/'projector-transfer-times.json.gz','wt') as f:
        json.dump(dict(grid=ts.tolist(),cases=raw),f,separators=(',',':'),allow_nan=False)


if __name__=='__main__':
    main()
