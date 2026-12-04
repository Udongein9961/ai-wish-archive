"""Integral-support lookup, cached block assembly and independent sparse-matrix routes."""
import ctypes
from itertools import combinations
from data import NativeSector,canonical,direct_spin1,np,published
from scipy.sparse.csgraph import connected_components


class SupportLookup:
    """Rediscover the full diagonal sign group from the current integral support on every call."""
    def __init__(self,m,alpha,beta):
        bits=1<<np.arange(m)
        one=bits[:,None]^bits
        self.code=np.concatenate([one.ravel(),(one[:,:,None,None]^one).ravel()])
        self.code_count=1<<m
        masks=np.arange(1,1<<(m-1))
        self.flip=(np.bitwise_count(masks[:,None]&np.arange(1<<m))&1).astype(bool)
        self.state=(alpha[:,None]^beta).ravel()
        self.cache={}
        self.bound=0.
        self.built=0
        self.classes=None

    def step(self,h,g):
        coeff=np.abs(np.concatenate([h.ravel(),g.ravel()]))
        active=np.bincount(self.code[coeff>1e-11],minlength=self.code_count)>0
        key=active.tobytes()
        item=self.cache.get(key)
        if item is None:
            valid=self.flip[~self.flip[:,active].any(axis=1)]
            forbidden=valid.any(axis=0)[self.code]
            # Each column of the packed signature describes one XOR state.
            codes=np.packbits(valid,axis=0).T
            if len(valid):
                _,labels=np.unique(codes,axis=0,return_inverse=True)
                state_labels=labels[self.state]
                ix=[np.flatnonzero(state_labels==k) for k in np.unique(state_labels)]
            else:
                labels=np.zeros(self.code_count,int)
                ix=[]
            item=ix,forbidden,labels
            self.cache[key]=item
            self.built+=1
        ix,forbidden,self.classes=item
        self.bound=float(2*coeff[forbidden].sum())
        return ix if self.bound<=1e-9 else []


class SwapTracker:
    """When the current cut fails, test every one-orbital transposition of that cut."""
    def __init__(self,m,alpha,beta):
        self.search=SupportLookup(m,alpha,beta)
        self.cut=None
        self.perms=None
        self.m=m
        self.events=[]
        self.swaps=[]

    def adopt(self,classes,blocks):
        self.classes=classes
        self.blocks=blocks
        bad=(classes!=classes[0])[self.search.code]
        k=self.m**2
        self.cut=(np.flatnonzero(bad[:k]),np.flatnonzero(bad[k:]))

    def step(self,h,g):
        if self.cut is not None:
            one,two=self.cut
            self.bound=float(2*(abs(h.ravel()[one]).sum()+abs(g.ravel()[two]).sum()))
            if self.bound<=1e-9:
                self.events.append('reuse')
                return self.blocks
            codes=np.arange(1<<self.m)
            if self.perms is None:
                self.pairs=list(combinations(range(self.m),2))
                self.perms=np.array([codes ^ ((((codes>>i)^(codes>>j))&1)*((1<<i)|(1<<j)))
                                     for i,j in self.pairs])
            mass=np.bincount(self.search.code,weights=2*abs(np.r_[h.ravel(),g.ravel()]),minlength=len(codes))
            candidates=self.classes[self.perms]
            bounds=(candidates!=self.classes[0])@mass
            idx=int(np.argmin(bounds))
            if bounds[idx]<=1e-9:
                classes=candidates[idx]
                labels=classes[self.search.state]
                blocks=[np.flatnonzero(labels==k) for k in np.unique(labels)]
                self.adopt(classes,blocks)
                self.bound=float(bounds[idx])
                self.events.append('swap')
                self.swaps.append(self.pairs[idx])
                return blocks
        ix=self.search.step(h,g)
        self.bound=self.search.bound
        self.events.append('search' if ix else 'fallback')
        self.cut=None
        if ix:
            self.adopt(self.search.classes,ix)
        return ix


class NativeBlocks:
    """Assemble only the requested determinant blocks with PySCF's production FCI kernels."""
    def __init__(self,m,a,b):
        self.native=NativeSector(m,a,b)
        self.m=m
        self.cache={}
        self.n=len(self.native.diag)

    def matrices(self,h,g,blocks):
        if not blocks:
            ix=np.arange(self.n)
            yield self.native.matrix(h,g),ix
            return
        # Group identity is independent of the order/names of the generators.
        key=canonical(blocks,self.n).tobytes()
        if key not in self.cache:
            plan=[]
            for ix in blocks:
                strings=[np.ascontiguousarray(x[ix]) for x in self.native.strings]
                out=np.zeros((len(ix),len(ix)))
                plan.append((ix,strings,out))
            self.cache[key]=plan
        native=self.native
        j=np.ascontiguousarray(np.einsum('iijj->ij',g))
        k=np.ascontiguousarray(np.einsum('ijji->ij',g))
        ph,pg,pj,pk=map(native.ptr,(h,g,j,k))
        direct_spin1.libfci.FCImake_hdiag_uhf(native.ptr(native.diag),ph,ph,pj,pj,pj,pk,pk,*native.diag_args)
        for ix,strings,out in self.cache[key]:
            out.fill(0)
            direct_spin1.libfci.FCIpspace_h0tril(native.ptr(out),ph,pg,*map(native.ptr,strings),
                                                 ctypes.c_int(self.m),ctypes.c_int(len(ix)))
            np.fill_diagonal(out,native.diag[ix])
            yield out,ix


def csr_parts(ref):
    _,labels=connected_components(ref,directed=False)
    return [np.flatnonzero(labels==k) for k in np.unique(labels)]


def csr_budget(ref):
    approximate=ref.copy()
    approximate.data[abs(approximate.data)<=1e-11]=0
    approximate.eliminate_zeros()
    count,labels=connected_components(approximate,directed=False)
    coo=ref.tocoo()
    cut=labels[coo.row]!=labels[coo.col]
    bound=np.bincount(coo.row[cut],weights=abs(coo.data[cut]),minlength=len(labels)).max()
    if bound>1e-9:
        return csr_parts(ref)
    return [np.flatnonzero(labels==k) for k in range(count)]


def sparse_matrices(ref,blocks):
    for ix in blocks:
        yield ref[ix][:,ix].toarray(),ix


class Exchange:
    """Alpha/beta interchange is an involution when the two occupations are equal."""
    def __init__(self,side):
        self.side=side
        self.cache={}

    def values(self,mat,ix):
        key=ix.tobytes()
        if key not in self.cache:
            swap=(ix%self.side)*self.side+ix//self.side
            if not np.array_equal(np.sort(swap),ix):
                self.cache[key]=None
            else:
                r=np.flatnonzero(ix<=swap)
                s=np.searchsorted(ix,swap[r])
                size=np.where(s==r,1,2)
                weight=np.sqrt(size[:,None]/size)
                self.cache[key]=(r,s,size,weight)
        plan=self.cache[key]
        if plan is None:
            return np.linalg.eigvalsh(mat)
        r,s,size,weight=plan
        # Native matrices contain a lower triangle; gather symmetric entries directly.
        def gather(cols):
            return mat[np.maximum(r[:,None],cols),np.minimum(r[:,None],cols)]
        direct=gather(r)
        reflected=gather(s)
        even=weight*(direct+reflected*(size==2))
        both=np.flatnonzero(size==2)
        odd=(direct-reflected)[np.ix_(both,both)]
        return np.concatenate([np.linalg.eigvalsh(even),np.linalg.eigvalsh(odd)])


def spectrum(matrices,e,exchange=None):
    parts=[np.linalg.eigvalsh(mat) if exchange is None else exchange.values(mat,ix)
           for mat,ix in matrices]
    return np.sort(np.concatenate(parts))+e
