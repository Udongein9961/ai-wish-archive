"""Reconstruct the existing eight point-group/CSF operator and its omitted couplings."""
from pathlib import Path
import sys
from dataclasses import dataclass
from hashlib import sha256

HERE=Path(__file__).resolve().parent
GAP=HERE.parent/'gap-study'
sys.path.insert(0,str(GAP))
from operators import case,cistring,matrix,np,rotate
from csf import TotalSpin
from recovery import laboratory
from verify import symmetric,wedge
from scipy.sparse import csr_matrix,vstack
from scipy.linalg import block_diag


def inputs():
    p=case('N2')
    with np.load(GAP/'quadrupole.npz') as z:
        assert z['source'].item()=='52c081bd2e5f5591b38b67d4d941b82f1a3b844b42b7ad34fd9a6b9aec745830'
        return p,z['v'],z['e'].item()


@dataclass
class Sector:
    h: np.ndarray
    slope: np.ndarray
    parts: list
    labels: np.ndarray

    def __post_init__(self):
        self.d=block_diag(*(a for a,b in self.parts))
        self.ds=block_diag(*(b for a,b in self.parts))


class Model:
    def __init__(self,p,v):
        q,ir=laboratory(p)
        h,g=rotate(p['h'],p['g'],q)
        self.q=q
        self.rotated=[matrix(p,h,g),matrix(p,np.ascontiguousarray(q.T@v@q),np.zeros_like(g))]
        a,b=[cistring.make_strings(range(len(h)),p[k]) for k in ('a','b')]
        occupied=(a[:,None]^b).ravel()
        labels=np.bitwise_xor.reduce(((occupied[:,None]>>np.arange(len(h)))&1)*ir,axis=1)
        spin=TotalSpin(len(h),a,b)
        by_spin={}
        for k in np.unique(labels):
            ix=np.flatnonzero(labels==k)
            sub=[m[np.ix_(ix,ix)] for m in self.rotated]
            for s,u in enumerate(spin.build(ix)):
                # Reproduce the lower triangle actually consumed by LAPACK in the frozen solver.
                pair=tuple(symmetric(u@(u@m).T) for m in sub)
                wide=csr_matrix((u.data,ix[u.indices],u.indptr),shape=(u.shape[0],len(labels)))
                by_spin.setdefault(s,[]).append((k,wide,pair))
        self.sectors=[]
        maps=[]
        for s,entries in sorted(by_spin.items()):
            u=vstack([wide for k,wide,pair in entries],format='csr')
            tags=np.concatenate([np.full(wide.shape[0],k) for k,wide,pair in entries])
            parts=[pair for k,wide,pair in entries]
            whole=[symmetric(u@(u@m).T) for m in self.rotated]
            self.sectors.append(Sector(*whole,parts,tags))
            maps.append(u)
        self.maps=vstack(maps,format='csr')

    def values(self,t,scalar=0):
        return np.sort(np.concatenate([np.linalg.eigvalsh(a+t*b) for sec in self.sectors for a,b in sec.parts]))+scalar
