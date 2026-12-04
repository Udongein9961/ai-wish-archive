"""Reconstruct spin-free spatial integrals from independently published low-particle sectors."""
import ctypes
from dataclasses import dataclass
from hashlib import sha256
from math import comb
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'two-hole-study'
sys.path.insert(0,str(OLD))
from solvers import Native, ParityReuse, cistring, direct_spin1, groups, np, values
from scipy.sparse import csr_matrix

LOCK='8d35e3bf15d6aa9063b9fe05572492b145b6294ca6c51222f5803e29caf4e7a1'


class NativeSector(Native):
    """Use the frozen native C-kernel calls with arbitrary physical spin occupations."""
    def __init__(self,m,a,b):
        if a==m-2:
            super().__init__(m,b)
            return
        na,nb=comb(m,a),comb(m,b)
        n=na*nb
        indices=np.arange(n)
        self.strings=[np.ascontiguousarray(cistring.addrs2str(m,k,ix),dtype=np.int64)
                      for k,ix in ((a,indices//nb),(b,indices%nb))]
        self.occ=[np.ascontiguousarray(cistring.gen_occslst(range(m),k),dtype=np.int32) for k in (a,b)]
        self.mat,self.diag=np.zeros((n,n)),np.empty(n)
        self.diag_args=tuple(ctypes.c_int(v) for v in (m,na,nb,a,b))+tuple(map(self.ptr,self.occ))
        self.off_args=tuple(map(self.ptr,self.strings))+(ctypes.c_int(m),ctypes.c_int(n))


@dataclass
class Point:
    name:str
    r:float
    m:int
    a:int
    b:int
    h:np.ndarray
    g:np.ndarray
    e:float
    hf:np.ndarray
    masks:tuple
    geometry:np.ndarray
    ref:csr_matrix
    fci:float


def load_one(path,name,r,mode='audit',labels=True):
    with np.load(path,allow_pickle=False) as z:
        hf=z['hf']
        m=len(hf)//2
        a,b=int(hf[::2].sum()),int(hf[1::2].sum())
        h=g=ref=None
        e=0.
        if mode!='csr':
            eye=np.eye(m)
            e=float(z['zero'])
            h=z['one']-e*eye
            hh=h[:,:,None,None]*eye+eye[:,:,None,None]*h
            g=np.ascontiguousarray(z['opposite'].reshape(m,m,m,m).transpose(0,2,1,3)-hh-e*eye[:,:,None,None]*eye)
            if mode=='audit':
                assert np.max(abs(z['other']-z['one']))<1e-10
                assert np.max(abs(h-h.T))<1e-10
                assert max(np.max(abs(g-g.transpose(p))) for p in ((1,0,2,3),(0,1,3,2),(2,3,0,1)))<1e-9
        if mode!='integrals':
            n=comb(m,a)*comb(m,b)
            ref=csr_matrix((z['data'],z['indices'],z['indptr']),shape=(n,n))
        return Point(name,r,m,a,b,h,g,e,hf,tuple(map(int,z['masks'])) if labels else (),
                     z['coord'] if mode=='audit' else None,ref,float(z['fci']) if mode=='audit' else None)


def load():
    assert sha256((OLD/'solvers.py').read_bytes()).hexdigest()==LOCK
    src=json.loads((HERE/'sources.json').read_bytes())
    scans={}
    for row in src['entries']:
        path=HERE/row['path']
        assert sha256(path.read_bytes()).hexdigest()==row['sha256']
        scans.setdefault(row['molecule'],[]).append(load_one(path,row['molecule'],row['r']))
    return scans


def canonical(blocks,n):
    ids=np.zeros(n,int)
    for ix in blocks:
        ids[ix]=ix.min()
    return ids


def published(ids,masks):
    bits=np.zeros(len(ids),int)
    for i,mask in enumerate(masks):
        bits |= (np.bitwise_count(ids & mask).astype(int)%2)<<i
    return [np.flatnonzero(bits==k) for k in np.unique(bits)]


def native_states(p):
    a=cistring.make_strings(range(p.m),p.a)
    b=cistring.make_strings(range(p.m),p.b)
    def spread(states,spin):
        out=np.zeros(len(states),np.int64)
        for k in range(p.m):
            out|=((states>>k)&1)<<(2*(p.m-k-1)+1-spin)
        return out
    ids=(spread(a,0)[:,None]+spread(b,1)).ravel()
    return a,b,ids
