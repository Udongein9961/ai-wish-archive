"""Integral-only frame proposals; every accepted cut uses the frozen budget check."""
from common import NativeSector,SupportLookup,np,rotate


def clusters(w):
    split=np.flatnonzero(np.diff(w)>1e-7*max(1.,np.ptp(w)))+1
    return [ix for ix in np.split(np.arange(len(w)),split) if len(ix)>1]


def frame(h,g,align):
    w,q=np.linalg.eigh((h+h.T)*.5)
    h1,g1=rotate(h,g,q)
    tied=clusters(w)
    if not align or len(tied)<2:
        return h1,g1,q
    # Pick one axis in the first multiplet. Its Coulomb field resolves the other axes.
    anchor=tied[0][0]
    t=np.eye(len(h))
    for ix in tied[1:]:
        field=g1[anchor,anchor][np.ix_(ix,ix)]
        _,t[np.ix_(ix,ix)]=np.linalg.eigh((field+field.T)*.5)
    h2,g2=rotate(h1,g1,t)
    return h2,g2,q@t


def laboratory(p):
    # AO group projectors are known only to this metadata comparator.
    proj=p['projectors']
    if not len(proj):
        raise ValueError('No checked AO representation')
    marker=np.einsum('g,gij->ij',np.arange(len(proj)),proj)
    w,q=np.linalg.eigh((marker+marker.T)*.5)
    return q,np.rint(w).astype(int)


def cost(blocks,n):
    return sum(len(ix)**3 for ix in blocks) if blocks else n**3


class Recovery:
    def __init__(self,m,a,b):
        self.lookup=SupportLookup(m,a,b)
        self.n=len(a)*len(b)
        self.native=None
        self.occupation=(int(a[0]).bit_count(),int(b[0]).bit_count())
        self.physical_checks=0
        self.previous=None

    def evaluate(self,h,g,q):
        ix=self.lookup.step(h,g)
        return h,g,q,ix,self.lookup.bound

    def solve(self,h,g,method):
        if method=='one':
            return self.evaluate(*frame(h,g,False))
        if method=='align':
            return self.evaluate(*frame(h,g,True))
        if method in ('sector','reuse'):
            if method=='reuse' and self.previous is not None:
                q,last_count=self.previous
                h0,g0=rotate(h,g,q)
                trial=self.evaluate(h0,g0,q)
                if len(trial[3])>=last_count:
                    return trial
            h1,g1,q=frame(h,g,True)
            answer=self.improve(h1,g1,q)
            self.previous=(q,len(answer[3])) if answer[3] else None
            return answer
        raise KeyError(method)

    def improve(self,h,g,q):
        base=self.evaluate(h,g,q)
        t=self.lookup
        mag=2*abs(np.r_[h.ravel(),g.ravel()])
        mass=np.bincount(t.code,weights=mag,minlength=t.code_count)
        # The loose threshold proposes cuts only. Acceptance uses the actual sector.
        candidates=np.flatnonzero((t.flip@mass)<1e-5)
        if not len(candidates):
            return base
        def partition(codes):
            label=codes[t.state]
            return [np.flatnonzero(label==k) for k in np.unique(label)]
        valid=t.flip[candidates]
        _,codes=np.unique(np.packbits(valid,axis=0).T,axis=0,return_inverse=True)
        if len(np.unique(codes[t.state]))<=max(1,len(base[3])):
            return base
        if self.native is None:
            self.native=NativeSector(len(h),*self.occupation)
        self.physical_checks+=1
        lower=self.native.matrix(h,g)
        weights=np.abs(np.tril(lower,-1))
        weights+=weights.T.copy()
        class_codes=np.zeros(t.code_count,int)
        # Prefer small measured leakage when a joint proposed cut is too expensive.
        def bound(codes):
            ls=codes[t.state]
            return float(np.sum(weights,axis=1,where=ls[:,None]!=ls).max())
        cap=bound(codes)
        if cap<=1e-9:
            return h,g,q,partition(codes),cap
        for v in sorted(valid,key=bound):
            new=2*class_codes+v
            if len(np.unique(new))>len(np.unique(class_codes)) and bound(new)<=1e-9:
                class_codes=new
        parts=partition(class_codes)
        if cost(parts,self.n)<cost(base[3],self.n):
            return h,g,q,parts,bound(class_codes)
        return base
