"""Published half-filled seven/eight-orbital archives and an independent H8 transfer."""
import json
from hashlib import sha256
from urllib.request import urlopen
from inputs import CATALOG, COMMIT, HERE, ROOT
from scipy.linalg import eigh
import h5py
import numpy as np


def molecular(fetch=False):
    data=(ROOT/'two-hole-study/catalog.json').read_bytes()
    assert sha256(data).hexdigest()==CATALOG
    for row in json.loads(data)['datasets']:
        m=row['active_spatial_orbitals']
        if row['active_electrons']!=m or m not in (7,8):
            continue
        name=row['id']
        path=HERE/'inputs'/(name+'.npz')
        if fetch and not path.exists():
            url=f'https://raw.githubusercontent.com/AsthanaLab/BenchmarkQC/{COMMIT}/'+row['integral_data_path']
            with urlopen(url,timeout=35) as response:
                raw=response.read()
            assert sha256(raw).hexdigest()==row['integral_sha256']
            path.write_bytes(raw)
        assert sha256(path.read_bytes()).hexdigest()==row['integral_sha256']
        with np.load(path,allow_pickle=False) as z:
            p=dict(h=z['one_body_integrals'],g=z['two_body_integrals'],e=z['core_constant'].item(),a=m-1,b=1)
        yield name,p,dict(sha256=row['integral_sha256'],published2S=row['spin_2S'])


def chains(shifted_field=False):
    root=ROOT/'orbital-scan'
    hashes={r['path']:r['sha256'] for r in json.loads((root/'sources.json').read_bytes())}
    for file in sorted((root/'raw/recirq/h_8_sto-3g').glob('*/*.hdf5')):
        files=[file]+[file.parent/(k+'.npy') for k in ('overlap','h_core','tei')]
        used={f.name:sha256(f.read_bytes()).hexdigest() for f in files}
        assert all(hashes[f.relative_to(root).as_posix()]==used[f.name] for f in files)
        with h5py.File(file) as z:
            e=float(z['nuclear_repulsion'][()])
            xyz=z['geometry/positions'][:]
        s,h,g=[np.load(f,allow_pickle=False) for f in files[1:]]
        _,q=eigh(h,s)
        p=dict(h=q.T@h@q,g=np.einsum('abcd,ai,bj,ck,dl->ijkl',g,q,q,q,q,optimize=True),e=e,a=7,b=1)
        source=dict(hashes=used,published2S=0)
        name='ReCirq_H8_'+file.parent.name
        if shifted_field:
            from pyscf import gto,scf
            mol=gto.M(atom=[('H',x) for x in xyz],unit='Angstrom',basis='sto-3g',verbose=0)
            checks=[float(abs(a-b).max()) for a,b in zip((s,h,g),(mol.intor_symmetric('int1e_ovlp'),
                    scf.hf.get_hcore(mol),mol.intor('int2e')),strict=True)]
            assert max(checks)<1e-8
            pos=mol.atom_coords()
            origin=pos.mean(axis=0)+pos[1]-pos[0]
            with mol.with_common_orig(origin):
                rr=mol.intor('int1e_rr',comp=9)
            v=q.T@(2*rr[8]-rr[0]-rr[4])@q
            p['direction']=(v+v.T)*.5
            source.update(originBohr=origin.tolist(),aoMax=checks)
            name+='@shift'
        yield name,p,source


def methylene():
    catalog=json.loads((ROOT/'two-hole-study/catalog.json').read_bytes())['datasets']
    for row in catalog:
        if not row['id'].startswith('ch2_cas6e6o_'):
            continue
        path=ROOT/'orbital-scan/raw/bqc'/row['id']/'inputs/source_integrals.npz'
        assert sha256(path.read_bytes()).hexdigest()==row['integral_sha256']
        with np.load(path,allow_pickle=False) as z:
            p=dict(h=z['one_body_integrals'],g=z['two_body_integrals'],e=z['core_constant'].item(),a=5,b=1)
        yield row['id'],p,dict(sha256=row['integral_sha256'],published2S=row['spin_2S'])


if __name__=='__main__':
    for name,_,_ in molecular(fetch=True):
        print(name,flush=True)
