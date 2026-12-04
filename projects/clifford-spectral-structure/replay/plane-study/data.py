"""Common input assembly, plus an independent representation-change control."""
from pathlib import Path
import hashlib
import json
import os
import re
import sys

for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','OMP_THREAD_LIMIT'):
    os.environ[key]='1'
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'mirror-transfer'))
from coupled import assemble,load,np

ROOT=HERE.parent/'orbital-scan'


def freeze_check():
    names={'planes.py':'562fe2372de24f86c20c89035f3fc935105ff414555834445d152ab90981b029',
           'proof.py':'b4716298bc2f3f3ca8fe844eeef1f00ac3d2f9f542d40afff29b3848f5e32b3d',
           '../mirror-transfer/coupled.py':'e5eb73ce84f5f65979968621f5fb031c2ed1303baec6eabdae018b9dd7d22684',
           '../mirror-transfer/lab_audit.py':'3c13e5f95663d70fce96f860a5f319ce8978b79c3eb5c9d1a26ff92086709ec4',
           '../mirror-transfer/axes.py':'3bf9661d124ad77ece1ca9822c0e437413ea8c8ffd647c0885e2cf04074dcec8'}
    for name,digest in names.items():
        assert hashlib.sha256((HERE/name).read_bytes()).hexdigest()==digest,name


def cases(holdout=False):
    manifest={e['path']:e['sha256'] for e in json.loads((ROOT/'sources.json').read_bytes())}
    def verify(path):
        assert hashlib.sha256(path.read_bytes()).hexdigest()==manifest[path.relative_to(ROOT).as_posix()]
    for prefix,name in ([('fes_','FeS'),('ch2_','CH2')] if holdout else [('n2_cc','N2')]):
        for path in sorted((ROOT/'raw/bqc').glob(prefix+'*/inputs/source_integrals.npz')):
            verify(path)
            point=float(re.search(r'(\d+(?:p\d+)?)(?:deg)?$',path.parents[1].name)[1].replace('p','.'))
            with np.load(path,allow_pickle=False) as z:
                yield name,point,dict(h=z['one_body_integrals'],g=z['two_body_integrals'],e=float(z['core_constant']))
    if holdout:
        import h5py
        from scipy.linalg import eigh
        for path in sorted((ROOT/'raw/recirq/h_6_sto-3g').rglob('*.hdf5')):
            verify(path)
            arrays=[]
            for field in ('overlap','h_core','tei'):
                p=path.parent/(field+'.npy');verify(p)
                arrays.append(np.load(p,allow_pickle=False))
            s,h,g=arrays
            _,basis=eigh(h,s)
            assert np.max(abs(basis.T@s@basis-np.eye(6)))<1e-12
            with h5py.File(path) as hf: e=float(hf['nuclear_repulsion'][()])
            yield 'H6',float(path.parent.name.split('_')[-1]),dict(
                e=e,h=basis.T@h@basis,g=np.einsum('abcd,ai,bj,ck,dl->ijkl',g,basis,basis,basis,basis,optimize=True))


def remix(case,seed):
    q,r=np.linalg.qr(np.random.default_rng(seed).standard_normal((6,6)))
    q=q*np.sign(np.diag(r))
    z={k:case[k] for k in ('h','g','e')}
    z['h']=q.T@z['h']@q
    z['g']=np.einsum('ijkl,ia,jb,kc,ld->abcd',z['g'],q,q,q,q,optimize=True)
    full=np.kron(q,q)
    discrepancy=np.linalg.norm(assemble(z)-full.T@assemble(case)@full,np.inf)
    assert discrepancy<1e-11
    return z,q
