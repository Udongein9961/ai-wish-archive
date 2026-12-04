"""Spin-resolved, real, chemist-indexed Hamiltonians. All matrices exclude e_core."""
import ctypes
from itertools import combinations
from math import comb
import os

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.sparse import coo_matrix
from pyscf import lib
from pyscf.fci import cistring, direct_spin1

lib.num_threads(1)


def fillings(m, k):
    return [sum(1 << i for i in group) for group in combinations(range(m), k)]


def sign_below(bits, p):
    return 1 - 2 * ((bits & ((1 << p)-1)).bit_count() % 2)


def exterior_maps(m, k):
    """Coefficient maps for a†p aq and the antisymmetrized pair integral."""
    states = fillings(m, k)
    index = {bits: i for i, bits in enumerate(states)}
    pairs = list(combinations(range(m), 2))
    dim = len(states)
    one, two = ([], [], []), ([], [], [])
    for col, bits in enumerate(states):
        for q in range(m):
            if not (bits >> q & 1):
                continue
            rest = bits ^ (1 << q)
            for p in range(m):
                if rest >> p & 1:
                    continue
                row = index[rest | (1 << p)]
                one[0].append(row*dim+col)
                one[1].append(p*m+q)
                one[2].append(sign_below(bits, q)*sign_below(rest, p))
        for j, (u, v) in enumerate(pairs):
            removed = (1 << u) | (1 << v)
            if bits & removed != removed:
                continue
            rest = bits ^ removed
            s = sign_below(bits, u)*sign_below(bits ^ (1 << u), v)
            for i, (p, q) in enumerate(pairs):
                added = (1 << p) | (1 << q)
                if rest & added:
                    continue
                row = index[rest | added]
                two[0].append(row*dim+col)
                two[1].append(i*len(pairs)+j)
                two[2].append(s*sign_below(rest, q)*sign_below(rest | (1 << q), p))
    def packed(triples, size):
        rows, cols, values = triples
        return coo_matrix((values, (rows, cols)), shape=(dim**2, size), dtype=float).tocsr()
    return packed(one, m*m), packed(two, len(pairs)**2)


class TwoHoles:
    def __init__(self, m, b):
        self.m = m
        self.nh, self.nb = comb(m, 2), comb(m, b)
        self.holes, _ = exterior_maps(m, 2)
        self.beta, self.beta_pair = exterior_maps(m, b) if b != 2 else (self.holes, None)
        pair = np.array(list(combinations(range(m), 2)))
        self.i, self.j = pair[:, 0, None], pair[:, 1, None]
        self.hi, self.bi = np.arange(self.nh), np.arange(self.nb)

    def matrix(self, h, g):
        m, nh, nb = self.m, self.nh, self.nb
        direct = np.einsum('iipq->pq', g)
        exchange = np.einsum('piiq->pq', g)
        shift = h.trace() + (direct.trace()-exchange.trace())/2
        i, j = self.i, self.j
        w = g[i,i.T,j,j.T] - g[i,j.T,j,i.T]
        hh = (self.holes @ (-(h+direct-exchange).T).ravel()).reshape(nh,nh) + w
        wb = w if self.beta_pair is None else (self.beta_pair @ w.ravel()).reshape(nb,nb)
        bb = (self.beta @ (h+direct).ravel()).reshape(nb,nb) + wb
        fields = self.beta @ g.reshape(m*m,m*m).T
        mixed = self.holes @ (-fields.T)
        tensor = np.ascontiguousarray(mixed.reshape(nh,nh,nb,nb).transpose(0,2,1,3))
        tensor[self.hi,:,self.hi,:] += bb
        tensor[:,self.bi,:,self.bi] += hh
        mat = tensor.reshape(nh*nb,nh*nb)
        mat.flat[::len(mat)+1] += shift
        return mat


def hole_to_native(m, b):
    """Basis a_v a_u |full-alpha> x |beta>, ordered by increasing hole tuples."""
    beta = fillings(m, b)
    addrb = [cistring.str2addr(m,b,mask) for mask in beta]
    addresses, phases = [], []
    for (u,v), mask in zip(combinations(range(m),2), fillings(m,2), strict=True):
        a = cistring.str2addr(m,m-2,((1 << m)-1)^mask)
        addresses.extend(a*len(beta)+i for i in addrb)
        phases.extend([(-1)**(u+v-1)]*len(beta))
    return np.array(addresses), np.array(phases)


class Native:
    """PySCF's full pspace lower triangle, with cached native string addresses."""
    def __init__(self, m, b):
        a = m-2
        na, nb = comb(m,a), comb(m,b)
        n = na*nb
        ids = np.arange(n)
        self.strings = [np.ascontiguousarray(cistring.addrs2str(m,k,ix),dtype=np.int64)
                        for k,ix in ((a,ids//nb),(b,ids%nb))]
        self.occ = [np.ascontiguousarray(cistring.gen_occslst(range(m),k),dtype=np.int32)
                    for k in (a,b)]
        self.mat, self.diag = np.zeros((n,n)), np.empty(n)
        self.diag_args = tuple(ctypes.c_int(v) for v in (m,na,nb,a,b)) + tuple(map(self.ptr,self.occ))
        self.off_args = tuple(map(self.ptr,self.strings)) + (ctypes.c_int(m),ctypes.c_int(n))

    @staticmethod
    def ptr(arr):
        return ctypes.c_void_p(arr.ctypes.data)

    def matrix(self, h, g):
        self.mat.fill(0.)
        j = np.ascontiguousarray(np.einsum('iijj->ij',g))
        k = np.ascontiguousarray(np.einsum('ijji->ij',g))
        ph, pg, pj, pk = map(self.ptr, (h,g,j,k))
        direct_spin1.libfci.FCImake_hdiag_uhf(self.ptr(self.diag),ph,ph,pj,pj,pj,pk,pk,*self.diag_args)
        direct_spin1.libfci.FCIpspace_h0tril(self.ptr(self.mat),ph,pg,*self.off_args)
        np.fill_diagonal(self.mat,self.diag)
        return self.mat


class ElectronMaps:
    """Cached sparse linear maps in the ordinary alpha/beta electron representation."""
    def __init__(self, m, b):
        self.na, self.nb = comb(m,m-2), comb(m,b)
        self.a, self.aa = exterior_maps(m,m-2)
        self.b, self.bb = exterior_maps(m,b)
        pair = np.array(list(combinations(range(m), 2)))
        self.i, self.j = pair[:,0,None], pair[:,1,None]
        self.ai, self.bi = np.arange(self.na), np.arange(self.nb)

    def matrix(self, h, g):
        m, na, nb = len(h), self.na, self.nb
        i,j = self.i,self.j
        w = (g[i,i.T,j,j.T]-g[i,j.T,j,i.T]).ravel()
        ha = (self.a @ h.ravel() + self.aa @ w).reshape(na,na)
        hb = (self.b @ h.ravel() + self.bb @ w).reshape(nb,nb)
        mixed = self.a @ (self.b @ g.reshape(m*m,m*m).T).T
        out = np.ascontiguousarray(mixed.reshape(na,na,nb,nb).transpose(0,2,1,3))
        out[self.ai,:,self.ai,:] += hb
        out[:,self.bi,:,self.bi] += ha
        return out.reshape(na*nb,na*nb)


def groups(h,g,alpha,beta,tol=1e-11,budget=1e-9,forbidden=None):
    """Find diagonal orbital sign symmetries and bound the discarded operator norm."""
    m = len(h)
    bits = 1 << np.arange(m)
    x = bits[:,None] ^ bits
    y = x[:,:,None,None] ^ x
    active = np.unique(np.r_[x[abs(h)>tol], y[abs(g)>tol]]).tolist()
    masks = [s for s in range(1,1 << (m-1)) if all((s & v).bit_count()%2 == 0 for v in active)]
    if not masks:
        return [], 0.
    bad = np.array([any((s&v).bit_count()%2 for s in masks) for v in range(1<<m)])
    # Each spin-resolved ladder monomial has operator norm at most one.
    bound = float(2*np.sum(abs(h[bad[x]]))+2*np.sum(abs(g[bad[y]])))
    if bound > budget:
        return [], bound
    states = [int(a)^int(b) for a in alpha for b in beta]
    label = np.array([sum(((s & v).bit_count()%2) << i for i,s in enumerate(masks)) for v in states])
    blocks = [np.flatnonzero(label==i) for i in np.unique(label)]
    if forbidden is not None and len(blocks)>1:
        forbidden.extend([np.flatnonzero(bad[x]),np.flatnonzero(bad[y])])
    return blocks if len(blocks)>1 else [], bound


class ParityReuse:
    """Revalidate just the symmetry-breaking integrals before reusing an orbital partition."""
    def __init__(self,alpha,beta,budget=1e-9):
        self.alpha,self.beta,self.budget=alpha,beta,budget
        self.forbidden=[]
        self.blocks=[]
        self.searches=0
        self.bounds=[]

    def step(self,h,g):
        if self.forbidden:
            one,two=self.forbidden
            bound=2*(np.sum(abs(h.ravel()[one]))+np.sum(abs(g.ravel()[two])))
            if bound<=self.budget:
                self.bounds.append(float(bound))
                return self.blocks
        self.searches+=1
        self.forbidden=[]
        self.blocks,bound=groups(h,g,self.alpha,self.beta,budget=self.budget,forbidden=self.forbidden)
        self.bounds.append(bound)
        return self.blocks


def values(mat, blocks):
    if not blocks:
        return np.linalg.eigvalsh(mat)
    return np.sort(np.concatenate([np.linalg.eigvalsh(mat[np.ix_(ix,ix)]) for ix in blocks]))
