from pathlib import Path
import hashlib
import json
import re
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'distorted-scan'))
from common import check_lock
from chemistry import integrals_vector,pairs
import numpy as np
from scipy.linalg import eigh

LOCK={'fast_direct.py':'320b89479251d0ffc65634694c3528e7a549d56de5397be9d2aab4407c276328',
      'direct.py':'95c0787b51fa1d346095d90c23914b74ecf075f7c15a82367c5663ebeb63d10b',
      'chemistry.py':'dbc144e0d328b1a58ac363d1ba71eef0d426ca686fd3e58bfb24b16920008ec3'}


def verify_files():
    check_lock()
    for name,want in LOCK.items():
        assert hashlib.sha256((HERE.parent/'distorted-scan'/name).read_bytes()).hexdigest()==want
    for e in json.loads((HERE/'sources.json').read_bytes()):
        assert hashlib.sha256((HERE/e['path']).read_bytes()).hexdigest()==e['sha256']


def project(e,h,g,core,act):
    one=h.copy()
    for i in core:
        e+=2*h[i,i]
        for j in core: e+=2*g[i,i,j,j]-g[i,j,j,i]
        one+=2*g[:,:,i,i]-g[:,i,i,:]
    return integrals_vector(e,one[np.ix_(act,act)],g[np.ix_(act,act,act,act)])


def row(kind,point,h,g,e,core,act,**extra):
    err=max(np.max(abs(h-h.T)),np.max(abs(g-g.swapaxes(0,1))),np.max(abs(g-g.transpose(2,3,0,1))))
    assert err<1e-10,(kind,err)
    # Restore exact element symmetry at the rounding scale, for both solvers.
    h=(h+h.T)/2
    g=(g+g.swapaxes(0,1))/2
    g=(g+g.swapaxes(2,3))/2
    g=(g+g.transpose(2,3,0,1))/2
    return dict(kind=kind,point=float(point),m=len(act),sourceM=len(h),active=list(map(int,act)),
        core=list(core),v=project(e,h,g,core,act),full=integrals_vector(e,h,g),
        permutationError=float(err),**extra)


def sigma_pi(z):
    c=z['active_mo_coeff'];s=z['ao_overlap']
    xyz=z['geometry_angstrom']
    assert np.max(abs(xyz[:,:2]))<1e-10 and np.max(abs(c.T@s@c-np.eye(6)))<1e-9
    names=[v.split()[-1] for v in z['ao_labels']]
    def weights(ends):
        ix=np.array([v.endswith(ends) for v in names])
        return np.sum(c[ix]*(s@c)[ix],axis=0)
    pi=weights(('px','py','dxz','dyz'))
    delta=weights(('dxy','dx2-y2'))
    assert np.max(abs(delta))<1e-8 and np.max(abs(pi-pi.round()))<1e-8
    labels=['pi' if a>0.5 else 'sigma' for a in pi]
    assert labels[:3].count('sigma')==labels[3:].count('sigma')==1
    return labels,z['active_hf_orbital_energies'].tolist(),pi.tolist()


def corpus():
    import h5py
    data={}
    for f in sorted((HERE/'raw/bqc').glob('*/inputs/source_integrals.npz')):
        d=f.parents[1]
        name=d.name
        meta=json.loads((d/'metadata.json').read_bytes())
        with np.load(f,allow_pickle=False) as z:
            h=z['one_body_integrals'];g=z['two_body_integrals'];e=float(z['core_constant'])
            kind=next(k for p,k in [('n2_cc','N2-ASF'),('n2_sto','N2-STO'),('c2h4','C2H4'),('ch2','CH2'),('fes_','FeS')] if name.startswith(p))
            point=float(re.search(r'(\d+(?:p\d+)?)(?:deg)?$',name)[1].replace('p','.'))
            act=list(range(len(h)));core=[];extra={}
            if kind=='N2-ASF':
                labels,energy,w=sigma_pi(z)
                act=[0,1,2,3+labels[3:].index('sigma')]
                extra=dict(labels=labels,energy=energy,piWeight=w)
            elif len(h)==6: core=[0];act=[1,2,3,4]
            ne=meta['active_space']['active_electrons'];spin=meta['active_space']['spin_2S']
            extra.update(ref=float(meta['reference_energy_hartree']),nalpha=(ne+spin)//2,nbeta=(ne-spin)//2)
            record=row(kind,point,h,g,e,core,act,**extra)
            data.setdefault(kind,[]).append(record)
    for f in sorted((HERE/'raw/recirq').rglob('*.hdf5')):
        d=f.parent
        s,h,g=(np.load(d/(k+'.npy'),allow_pickle=False) for k in ('overlap','h_core','tei'))
        with h5py.File(f) as z:
            e=float(z['nuclear_repulsion'][()]);hf=float(z['hf_energy'][()])
        m=len(h)
        _,c=eigh(h,s)
        gh=np.einsum('abcd,ai,bj,ck,dl->ijkl',g,c,c,c,c,optimize=True)
        h=c.T@h@c
        ncore=m//2-2;act=list(range(ncore,ncore+4));core=list(range(ncore))
        # Confirm the full input tensors using a damped closed-shell SCF energy.
        density=np.eye(m)[:,:m//2]@np.eye(m)[:,:m//2].T
        for _ in range(1200):
            fock=h+2*np.einsum('abij,ij->ab',gh,density)-np.einsum('aijb,ij->ab',gh,density)
            _,u=np.linalg.eigh(fock);new=u[:,:m//2]@u[:,:m//2].T
            if np.max(abs(density-new))<1e-11: break
            density=.65*density+.35*new
        else: raise ValueError('HF did not converge')
        err=abs(e+np.sum((h+fock)*density)-hf)
        assert err<1e-7,(f,err)
        point=float(d.name.split('_')[-1]);kind=f'H{m}'
        data.setdefault(kind,[]).append(row(kind,point,h,gh,e,core,act,hfError=float(err)))
    return {k:sorted(v,key=lambda a:a['point']) for k,v in data.items()}
