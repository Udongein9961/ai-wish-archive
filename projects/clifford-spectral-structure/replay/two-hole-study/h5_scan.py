"""Recalculate real H5 bond stretches from the published geometry, then time full spectra."""
from random import Random
from time import perf_counter
import gc
import json
from study import (HERE, inputs, Native, TwoHoles, CachedSD, cistring, fillings, groups,
                   values, np, direct_spin1)
from adaptive import FieldReuse
from solvers import ParityReuse
from pyscf import ao2mo, gto, scf, symm


def scan():
    _,samples=inputs()
    case=next(x for x in samples if x[1]==5)
    with np.load(HERE/'inputs'/(case[0]+'.npz')) as raw:
        xyz=raw['geometry_angstrom']
    output=[]
    for length in np.linspace(.8,1.2,17):
        mol=gto.M(atom=[('H',r*length) for r in xyz],basis='sto-3g',unit='Angstrom',
                  charge=0,spin=1,symmetry='D2h',verbose=0)
        mf=scf.ROHF(mol)
        mf.conv_tol=1e-12
        mf.kernel()
        assert mf.converged
        c=mf.mo_coeff
        irreps=symm.label_orb_symm(mol,mol.irrep_id,mol.symm_orb,c)
        h=np.ascontiguousarray(c.T@mf.get_hcore()@c)
        g=np.ascontiguousarray(ao2mo.restore(1,ao2mo.kernel(mol,c),5))
        e=mol.energy_nuc()
        _,mat=direct_spin1.pspace(h,g,5,(3,2),np=100)
        spec=np.linalg.eigvalsh(mat)+e
        if length==1.:
            _,old=direct_spin1.pspace(case[3],case[4],5,(3,2),np=100)
            anchor=float(max(abs(spec-np.linalg.eigvalsh(old)-case[5])))
            assert anchor<1e-8
        output.append((length,h,g,e,irreps,spec))
    return output,anchor


def metadata_blocks(alpha,beta,irreps):
    def orbital_product(mask):
        val=0
        for p,ir in enumerate(irreps):
            if int(mask)>>p&1:
                val^=int(ir)
        return val
    a=np.array(list(map(orbital_product,alpha)))
    b=np.array(list(map(orbital_product,beta)))
    labels=(a[:,None]^b).ravel()
    return [np.flatnonzero(labels==i) for i in np.unique(labels)]


def main():
    seq,anchor=scan()
    records=[]
    rng=Random(53012)
    modes=['pspace','native','nativeIrreps','nativeParity','nativeTracked','holes','holeParity','cachedSD','fieldFull','fieldSpin']
    for rep in range(9):
        rng.shuffle(modes)
        for mode in modes:
            gc.collect()
            start=perf_counter()
            if mode.startswith('field'):
                plan=FieldReuse(5,2,mode)
            elif mode in ('holes','holeParity'):
                plan=TwoHoles(5,2)
            elif mode=='cachedSD':
                plan=CachedSD(5,2)
            else:
                plan=None if mode=='pspace' else Native(5,2)
            if mode in ('nativeIrreps','nativeParity','holeParity','nativeTracked'):
                if mode=='holeParity':
                    sa,sb=[31^s for s in fillings(5,2)],fillings(5,2)
                else:
                    sa,sb=cistring.make_strings(range(5),3),cistring.make_strings(range(5),2)
            tracked=ParityReuse(sa,sb) if mode=='nativeTracked' else None
            by_irreps={}
            setup=(perf_counter()-start)*1000
            ts=[];errs=[]
            for _,h,g,e,ir,spec in seq:
                start=perf_counter()
                if mode.startswith('field'):
                    v=plan.spectrum(h,g)+e
                else:
                    mat=plan.matrix(h,g) if plan else direct_spin1.pspace(h,g,5,(3,2),np=100)[1]
                    ix=[]
                    if mode=='nativeIrreps':
                        key=tuple(ir)
                        if key not in by_irreps:
                            by_irreps[key]=metadata_blocks(sa,sb,ir)
                        ix=by_irreps[key]
                    elif mode.endswith('Parity'):
                        ix=groups(h,g,sa,sb)[0]
                    elif tracked:
                        ix=tracked.step(h,g)
                    v=values(mat,ix)+e
                    del mat
                ts.append((perf_counter()-start)*1000)
                errs.append(float(max(abs(v-spec))))
            assert max(errs)<1e-9
            if mode.startswith('field'):
                assert plan.misses==len(seq)
            records.append(dict(mode=mode,rep=rep,setup=setup,steps=ts,maxError=max(errs),
                                misses=getattr(plan,'misses',None),searches=getattr(tracked,'searches',None),
                                maxCutBound=max(tracked.bounds) if tracked else None))
        print('H5 stretch',rep+1,'/ 9',flush=True)
    # Reorder unlike irreps, destroy diagonal symmetry through mixing, then restore it.
    sa,sb=cistring.make_strings(range(5),3),cistring.make_strings(range(5),2)
    checker=ParityReuse(sa,sb)
    _,h,g,e,_,ref=seq[0]
    rng=np.random.default_rng(3179)
    q,_=np.linalg.qr(rng.normal(size=(5,5)))
    checks=[]
    for rot in (np.eye(5),np.eye(5),np.eye(5)[:,[1,0,2,3,4]],q,np.eye(5)):
        hr=np.ascontiguousarray(rot.T@h@rot)
        gr=np.ascontiguousarray(np.einsum('abcd,ai,bj,ck,dl->ijkl',g,rot,rot,rot,rot,optimize=True))
        parts=checker.step(hr,gr)
        err=float(max(abs(values(Native(5,2).matrix(hr,gr),parts)+e-ref)))
        assert err<1e-9
        checks.append(dict(searches=checker.searches,blocks=len(parts) or 1,maxError=err))
    assert [v['searches'] for v in checks]==[1,1,2,3,4]
    result=dict(anchorError=anchor,controls=checks,lengths=[v[0] for v in seq],lowest=[v[-1][0] for v in seq],
                irreps=[v[-2].tolist() for v in seq],records=records)
    (HERE/'h5-scan.json').write_text(json.dumps(result,indent=1)+'\n')


if __name__=='__main__':
    main()
