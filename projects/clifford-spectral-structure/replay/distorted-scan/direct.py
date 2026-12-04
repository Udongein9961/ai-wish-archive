"""Compare direct lower-triangle synthesis to the dense Walsh implementation."""
from common import HERE
from collections import defaultdict
from scan import CutForms,Layout,group_ids,np,sectors,spin_parity_groups
from scipy.sparse import coo_matrix


class LowerTriangles:
    def __init__(self,p,groups):
        by_size=defaultdict(list)
        for g in groups: by_size[len(g)].append(g)
        flipped=[]; columns=[]; targets=[]
        self.batches=[]
        start=0
        for width,group in by_size.items():
            g=np.array(group)
            i,j=np.tril_indices(width)
            flipped.append((g[:,i]^g[:,j]).ravel())
            columns.append(g[:,j].ravel())
            targets.extend((start+np.arange(len(g))[:,None]*width**2+i*width+j).ravel())
            end=start+len(g)*width**2
            self.batches.append((start,end,len(g),width))
            start=end
        self.buf=np.zeros(start)
        self.targets=np.asarray(targets)
        x=np.concatenate(flipped)
        j=np.concatenate(columns)
        signs=np.array([(-1)**a.bit_count() for a in range(p.size)])
        rr=[];cc=[];vv=[]
        for i,flip in enumerate(p.flips):
            dest=np.flatnonzero(x==flip)
            terms=np.flatnonzero(p.inv==i)
            if len(dest):
                rr.extend(np.repeat(dest,len(terms)))
                cc.extend(np.tile(terms,len(dest)))
                vv.extend(signs[j[dest,None]&p.z[terms]].ravel())
        self.map=coo_matrix((np.asarray(vv,float),(rr,cc)),shape=(len(x),len(p.words))).tocsr()

    def spectrum(self,c):
        self.buf[self.targets]=self.map@c
        values=[]
        for a,b,k,width in self.batches:
            block=self.buf[a:b]
            values.append(block if width==1 else np.linalg.eigvalsh(block.reshape(k,width,width),UPLO='L').ravel())
        return np.sort(abs(np.concatenate(values)))


class Direct:
    def __init__(self,known=False):
        self.words=self.groups=None
        self.known=known

    def compile(self):
        self.batch=LowerTriangles(self.p,self.groups)
        if not self.known:
            self.cert=CutForms(self.p,self.cut)

    def step(self,s):
        changed=self.words!=s['terms'].keys()
        if changed:
            self.p=Layout(s)
            self.words=set(s['terms'])
        p=self.p
        c=p.coefficients(s)
        if self.known:
            if changed:
                self.groups=spin_parity_groups(p)
                self.compile()
            return self.batch.spectrum(c),'known',changed
        if self.groups is not None:
            if changed: self.compile()
            self.b=self.cert.bound(c)
            if self.b<=1e-10: return self.batch.spectrum(c),'bound',changed
        h=p.scatter(p.synthesize(c))
        self.groups=sectors(abs(h)>2**-42*max(1.,abs(h).max())/p.size)
        ids=group_ids(self.groups,p.size)
        self.cut=ids[:,None]!=ids
        self.compile()
        self.b=self.cert.bound(c)
        if self.b>1e-10:
            self.groups=[p.cols]
            self.cut=np.zeros_like(self.cut)
            self.compile()
            self.b=0.
        return self.batch.spectrum(c),'build',changed
