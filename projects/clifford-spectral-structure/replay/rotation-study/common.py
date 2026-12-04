"""Shared frozen backends, integral rotations and compact experiment snapshots."""
from hashlib import sha256
from math import comb
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'parity-transfer'))
from data import NativeSector,cistring,direct_spin1,np
from routes import Exchange,NativeBlocks,SupportLookup,SwapTracker,csr_budget,sparse_matrices,spectrum
sys.path.insert(0,str(HERE))


def freeze():
    checks={'parity-transfer/routes.py':'ee4ddce0619820264843611213c101b0a58cc04e46a9d8e0613ae29c8ade029a',
            'two-hole-study/solvers.py':'8d35e3bf15d6aa9063b9fe05572492b145b6294ca6c51222f5803e29caf4e7a1'}
    for path,digest in checks.items():
        assert sha256((ROOT/path).read_bytes()).hexdigest()==digest


def rotate(h,g,q):
    m=len(h)
    qq=np.kron(q,q)
    return np.ascontiguousarray(q.T@h@q),np.ascontiguousarray((qq.T@g.reshape(m*m,m*m)@qq).reshape(g.shape))


def full(h,g,e,a,b):
    n=comb(len(h),a)*comb(len(h),b)
    _,mat=direct_spin1.pspace(h,g,len(h),(a,b),np=n)
    return np.linalg.eigvalsh(mat)+e


def points():
    freeze()
    out={}
    for path in sorted((HERE/'cases').glob('*.npz')):
        with np.load(path,allow_pickle=False) as z:
            pt={k:(z[k].item() if z[k].ndim==0 else z[k]) for k in z}
        out.setdefault(pt['family'],[]).append(pt)
    for seq in out.values():
        seq.sort(key=lambda pt:pt['r'])
    assert {k:len(v) for k,v in out.items()}=={'N2':12,'O2':2,'H2O-Boys':9,'BeH2-Boys':9}
    return out
