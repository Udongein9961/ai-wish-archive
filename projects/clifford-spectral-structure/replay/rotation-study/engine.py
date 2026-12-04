"""Comparable end-to-end integral routes using a shared PySCF/LAPACK backend."""
from common import (Exchange,NativeBlocks,SupportLookup,SwapTracker,cistring,csr_budget,
                    np,rotate,sparse_matrices,spectrum)
from recovery import Recovery,laboratory
from refine import refined
from scipy.sparse import csr_matrix
from csf import TotalSpin


class Engine:
    def __init__(self,m,a,b,mode):
        self.method=mode.split('+')[0]
        self.a,self.b=[cistring.make_strings(range(m),k) for k in (a,b)]
        self.spin=Exchange(len(self.a)) if mode.endswith('+spin') and a==b else None
        if mode.endswith('+csf'):
            self.spin=TotalSpin(m,self.a,self.b)
        self.native=NativeBlocks(m,a,b)
        self.meta={}
        if self.method=='frozen':
            self.detect=SwapTracker(m,self.a,self.b)
        elif self.method not in ('whole','graph','known','upstream'):
            self.recover=Recovery(m,self.a,self.b)

    def from_labels(self,h,g,ir):
        key=tuple(ir)
        if key not in self.meta:
            x=ir[:,None]^ir
            forbidden=((x!=0),(x[:,:,None,None]!=x))
            one=np.arange(1<<len(ir))
            label=np.zeros_like(one)
            for p,num in enumerate(ir):
                label^=((one>>p)&1)*num
            signs=label[(self.a[:,None]^self.b).ravel()]
            blocks=[np.flatnonzero(signs==k) for k in np.unique(signs)]
            self.meta[key]=forbidden,blocks
        (bx,by),blocks=self.meta[key]
        bound=float(2*(abs(h[bx]).sum()+abs(g[by]).sum()))
        return blocks,bound

    def plan(self,p):
        h,g=p['h'],p['g']
        eye=np.eye(len(h))
        name=self.method
        if name=='whole':
            return h,g,eye,[],0.
        if name=='frozen':
            ix=self.detect.step(h,g)
            return h,g,eye,ix,self.detect.bound
        if name in ('lab','known','upstream'):
            if name=='lab':
                q,ir=laboratory(p)
                hh,gg=rotate(h,g,q)
            else:
                q,ir=p['canonicalMap'],p['orbitalIrreps']
                hh,gg=(rotate(h,g,q) if name=='known' else (p['canonicalH'],p['canonicalG']))
            ix,bound=self.from_labels(hh,gg,ir)
            if bound<=1e-9:
                return hh,gg,q,ix,bound
            if name=='lab':
                return self.recover.improve(hh,gg,q)
            return h,g,eye,[],0.
        if name=='refined':
            return refined(self.recover,h,g)
        return self.recover.solve(h,g,name)

    def solve(self,p):
        if self.method=='graph':
            mat=self.native.native.matrix(p['h'],p['g'])
            sparse=csr_matrix(mat+np.tril(mat,-1).T)
            blocks=csr_budget(sparse)
            return spectrum(sparse_matrices(sparse,blocks),p['e'],self.spin)
        h,g,_,blocks,_=self.plan(p)
        return spectrum(self.native.matrices(h,g,blocks),p['e'],self.spin)
