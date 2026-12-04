"""Prepare unmodified published integral frames and explicitly identified local Boys frames."""
import json
from hashlib import sha256
from common import HERE,ROOT,freeze,full,np
from data import load as penny
from orbitals import canonical_rhf
from pyscf import ao2mo,gto,lo,scf
from scipy.linalg import solve
from scipy.optimize import linear_sum_assignment


def projectors(mol,c):
    s=mol.intor_symmetric('int1e_ovlp')
    assert np.max(abs(c.T@s@c-np.eye(c.shape[1])))<1e-7
    # Project each AO point-group irrep into the supplied active orbital frame.
    out=np.zeros((8,c.shape[1],c.shape[1]))
    for ir,basis in zip(mol.irrep_id,mol.symm_orb,strict=True):
        v=basis.T@s@c
        out[ir]=v.T@solve(basis.T@s@basis,v,assume_a='pos')
    assert np.max(abs(out.sum(axis=0)-np.eye(c.shape[1])))<1e-7
    return out


def save(family,r,a,b,h,g,e,proj,ref,**extra):
    assert h.shape==proj.shape[1:] and len(ref)>1
    out=HERE/'cases'
    out.mkdir(exist_ok=True)
    np.savez_compressed(out/f'{family}_{r:.4f}.npz',family=family,r=r,a=a,b=b,
                        h=h,g=g,e=e,projectors=proj,ref=ref,**extra)


def published():
    catalog=json.loads((ROOT/'two-hole-study/catalog.json').read_bytes())['datasets']
    for row in catalog:
        key=row['id']
        if not (row['system']=='O2' or key.startswith('n2_ccpvdz_cas6e6o_fixed_size_asf_')):
            continue
        is_n=row['system']=='N2'
        path=(ROOT/'orbital-scan/raw/bqc'/key/'inputs/source_integrals.npz' if is_n else HERE/'inputs'/(key+'.npz'))
        assert sha256(path.read_bytes()).hexdigest()==row['integral_sha256']
        with np.load(path,allow_pickle=False) as z:
            element='N' if is_n else 'O'
            mol=gto.M(atom=list(zip([element]*2,z['geometry_angstrom'])),unit='Angstrom',
                      basis='cc-pvdz' if is_n else 'aug-cc-pvtz',spin=row['spin_2S'],symmetry='D2h',verbose=0)
            h0,g0=z['one_body_integrals'],z['two_body_integrals']
            e=z['core_constant'].item()
            a=(row['active_electrons']+row['spin_2S'])//2
            b=row['active_electrons']-a
            ref=full(h0,g0,e,a,b)
            if is_n:
                assert np.max(abs(mol.intor_symmetric('int1e_ovlp')-z['ao_overlap']))<1e-8
                h,g,c=z['selected_frame_one_body'],z['selected_frame_two_body'],z['selected_mp2_natural_coeff']
            else:
                h,g,c=h0,g0,z['active_mo_coeff']
            metric_error=float(np.max(abs(c.T@mol.intor_symmetric('int1e_ovlp')@c-np.eye(c.shape[1]))))
            proj=projectors(mol,c) if metric_error<1e-7 else np.empty((0,len(h),len(h)))
            save(row['system'],row['point_label'],a,b,h,g,e,proj,ref,
                 archive=key,authorEnergy=row['reference_energy_hartree'],aoMetricError=metric_error,
                 frameError=float(np.max(abs(full(h,g,e,a,b)-ref))))


def boys():
    for family,seq in penny().items():
        if family not in ('H2O','BeH2'):
            continue
        for p in seq:
            mol,c,_,labels=canonical_rhf(p)
            pieces=[];grad=[];spreads=[];starts=[]
            s=mol.intor_symmetric('int1e_ovlp')
            for block in (c[:,:p.a],c[:,p.a:]):
                trials=[]
                for seed in (None,1937,4871):
                    init=block
                    if seed is not None:
                        trial=np.random.default_rng(seed).normal(size=(block.shape[1],)*2)
                        init=block@np.linalg.qr(trial)[0]
                    opt=lo.Boys(mol,init)
                    if seed is not None:
                        opt.init_guess=None
                    opt.conv_tol=1e-12
                    coeff=opt.kernel()
                    trials.append((opt.cost_function(),coeff,np.linalg.norm(opt.get_grad())))
                costs=[t[0] for t in trials]
                pick=next(j for j,value in enumerate(costs) if value<=min(costs)+1e-10)
                _,coeff,gradient=trials[pick]
                overlap=block.T@s@coeff
                idx=linear_sum_assignment(-abs(overlap)**2)[1]
                pieces.append(coeff[:,idx]*np.sign(overlap[np.arange(len(idx)),idx]))
                grad.append(float(gradient));spreads.append(costs);starts.append(pick)
            localized=np.column_stack(pieces)
            hcore=scf.hf.get_hcore(mol)
            def integrals(coeff):
                return coeff.T@hcore@coeff,ao2mo.restore(1,ao2mo.kernel(mol,coeff),p.m)
            h0,g0=integrals(c)
            h,g=integrals(localized)
            e=mol.energy_nuc()
            ref=full(h0,g0,e,p.a,p.b)
            original=np.linalg.eigvalsh(p.ref.toarray())
            save(family+'-Boys',p.r,p.a,p.b,h,g,e,projectors(mol,localized),ref,
                 fileSpectrumGap=float(max(abs(ref-original))),boysGradient=max(grad),
                 spreads=np.array(spreads),starts=np.array(starts),
                 canonicalH=h0,canonicalG=g0,
                 canonicalMap=localized.T@mol.intor_symmetric('int1e_ovlp')@c,
                 orbitalIrreps=np.array([mol.irrep_id[mol.irrep_name.index(x)] for x in labels]))


if __name__=='__main__':
    freeze()
    published()
    boys()
