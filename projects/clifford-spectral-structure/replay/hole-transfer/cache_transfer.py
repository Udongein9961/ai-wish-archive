"""Reuse global dyadic nodes, isolate setup savings, and test the frozen policy on ReCirq H6."""
import json
from hashlib import sha256
from random import Random
from statistics import median
from time import perf_counter_ns

import h5py
import pyscf
from pyscf import gto, scf
from scipy.linalg import eigh
from horizon_policy import AffineHole, ROOT
from horizon_dyadic import (COUNT, MS_PER_LEAF, step_ms, SPAN, HERE, Probe, ClusterPencil,
                            FixedPencil, inputs, grid, np, trial, audit_blocks, fixed_cap, full, dyadic)


def fitted(cls, fixed, **settings):
    bank=cls.__new__(cls)
    bank.h,bank.v,bank.e=fixed.h,fixed.v,fixed.e
    bank.construct(SPAN,**settings)
    return bank


def windows(side):
    lo,hi=-SPAN,SPAN
    target=side*SPAN/3
    for depth in range(1,5):
        mid=(lo+hi)*.5
        if target<mid:
            hi=mid
        else:
            lo=mid
        if depth>=2:
            yield 2**depth,(lo,hi)


def probe(fixed,mode,side=1):
    # Both dictionaries are scoped to this specific assembled operator and width.
    nodes={} if mode!='none' else None
    pieces={} if mode=='pieces' else None
    total=0
    for leaves,window in windows(side):
        scan=fitted(Probe,fixed,window=window,node_cache=nodes,interval_cache=pieces,collect=True)
        total+=scan.nodes
        if scan.segments[0] is None:
            continue
        ts=np.linspace(*window,9)
        for m in (fixed,scan):
            m.values(ts[4],m.e)
        diff=[]
        for i in range(4):
            if i%2:
                fast=step_ms(scan,ts)
                direct=step_ms(fixed,ts)
            else:
                direct=step_ms(fixed,ts)
                fast=step_ms(scan,ts)
            diff.append(direct-fast)
        saving=COUNT*median(diff)-leaves*MS_PER_LEAF
        return saving>0,nodes,pieces,dict(leaves=leaves,probeNodes=total,saving=saving)
    return False,nodes,pieces,dict(leaves=None,probeNodes=total,saving=None)


def select(p,v,mode,log):
    fixed=FixedPencil(p,SPAN,direction=v)
    local,nodes,pieces,info=probe(fixed,mode)
    bank=fitted(ClusterPencil,fixed,node_cache=nodes,interval_cache=pieces) if local else fixed
    info['productionNodes']=bank.nodes if local else 0
    log.append(info)
    return ('local' if local else 'fixed'),bank


def controlled(fixed,rng):
    # Fix the branch and route before timing the remaining production build.
    _,nodes,pieces,_=probe(fixed,'pieces')
    settings={'none':{},'nodes':dict(node_cache=nodes),'pieces':dict(node_cache=nodes,interval_cache=pieces)}
    runs=[]
    for _ in range(7):
        order=list(settings)
        rng.shuffle(order)
        row={}
        for m in order:
            tick=perf_counter_ns()
            bank=fitted(ClusterPencil,fixed,**settings[m])
            row[m]=dict(ms=(perf_counter_ns()-tick)*1e-6,nodes=bank.nodes)
        runs.append(row)
    original=fitted(ClusterPencil,fixed)
    for m in ('nodes','pieces'):
        copy=fitted(ClusterPencil,fixed,**settings[m])
        assert original.ends==copy.ends
        for a,b in zip(original.segments,copy.segments,strict=True):
            assert (a is None)==(b is None)
            if a is not None:
                assert a.upper==b.upper and all(np.array_equal(x,y) for x,y in
                      zip((*a.matrices,*a.vectors,*a.groups),(*b.matrices,*b.vectors,*b.groups),strict=True))
        for t in grid()*10:
            assert np.array_equal(original.values(t,fixed.e),copy.values(t,fixed.e))
    return runs,audit_blocks(original)


def hydrogen(origins=((0,'H6center'),(1,'H6shift'))):
    root=ROOT/'orbital-scan'
    hashes={r['path']:r['sha256'] for r in json.loads((root/'sources.json').read_bytes())}
    for path in sorted((root/'raw/recirq/h_6_sto-3g').glob('*/*.hdf5')):
        files=[path]+[path.parent/(k+'.npy') for k in ('overlap','h_core','tei')]
        digests={f.name:sha256(f.read_bytes()).hexdigest() for f in files}
        assert all(digests[f.name]==hashes[f.relative_to(root).as_posix()] for f in files)
        s,h,g=[np.load(f,allow_pickle=False) for f in files[1:]]
        with h5py.File(path) as z:
            xyz=z['geometry/positions'][:]
            e=float(z['nuclear_repulsion'][()])
        mol=gto.M(atom=[('H',x) for x in xyz],unit='Angstrom',basis='sto-3g',verbose=0)
        checks=[float(abs(x-y).max()) for x,y in zip((s,h,g),(mol.intor_symmetric('int1e_ovlp'),
                       scf.hf.get_hcore(mol),mol.intor('int2e')),strict=True)]
        assert max(checks)<1e-8 and abs(mol.energy_nuc()-e)<1e-7
        _,c=eigh(h,s)
        p=dict(h=c.T@h@c,g=np.einsum('abcd,ai,bj,ck,dl->ijkl',g,c,c,c,c,optimize=True),
               a=5,b=1,e=e,r=float(path.parent.name.split('_')[-1]))
        positions=mol.atom_coords()
        for shift,tag in origins:
            origin=positions.mean(axis=0)+shift*(positions[1]-positions[0])
            with mol.with_common_orig(origin):
                rr=mol.intor('int1e_rr',comp=9)
            v=c.T@(2*rr[8]-rr[0]-rr[4])@c
            yield tag,p,(v+v.T)*.5,dict(hashes=digests,originBohr=origin.tolist(),aoMax=checks)


def datasets():
    for tag,axis in [('N2xy',(1,1,0)),('N270',(np.sin(np.deg2rad(70)),0,np.cos(np.deg2rad(70))))]:
        for p,v,d in inputs(axis):
            yield tag,p,v,dict(archive=d)
    yield from hydrogen()


def run():
    assert pyscf.lib.num_threads()==1
    rng=Random(38647)
    ts=grid()*10
    cases=[]
    for tag,p,v,source in datasets():
        refs=[full(p['h']+t*v,p['g'],p['e'],p['a'],p['b']) for t in ts]
        assert np.isfinite(refs).all()
        modes=('none','nodes','pieces')
        logs={m:[] for m in modes}
        builders={m:lambda m=m:select(p,v,m,logs[m]) for m in modes}
        builders.update(old=lambda:dyadic(p,v)[0],local=lambda:('local',ClusterPencil(p,SPAN,direction=v)),
            fixed=lambda:('fixed',FixedPencil(p,SPAN,direction=v)),hole=lambda:('hole',AffineHole(p,direction=v)))
        runs=[]
        for _ in range(5):
            order=list(builders)
            rng.shuffle(order)
            runs.append({m:trial(builders[m],COUNT,ts,refs,p['e']) for m in order})
        fixed=builders['fixed']()[1]
        replay,proof=controlled(fixed,rng)
        negative=[probe(fixed,'pieces',-1)[3] for _ in range(5)] if tag.startswith('H6') else []
        cases.append(dict(tag=tag,r=p['r'],source=source,runs=runs,log=logs,controlled=replay,
                          localProof=proof,fixedProof=fixed_cap(fixed),negative=negative))
        print(tag,p['r'],flush=True)
    assert len(cases)==36
    data=dict(seed=38647,count=COUNT,threads=pyscf.lib.num_threads(),cases=cases)
    (HERE/'cache-transfer.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    run()
