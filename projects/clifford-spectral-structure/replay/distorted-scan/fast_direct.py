"""Compile boundary classes using a basis of binary phase differences."""
from direct import Direct,LowerTriangles
from scan import CutForms,np
from scipy.sparse import csr_matrix
from collections import defaultdict


def phase_basis(masks):
    pivots={}
    for z in masks:
        v=int(z)
        while v:
            k=v.bit_length()-1
            if k not in pivots:
                pivots[k]=v
                break
            v^=pivots[k]
    return list(pivots.values())


class FormBuilder:
    def __init__(self,p):
        self.parity=np.array([i.bit_count()%2 for i in range(p.size)],np.int8)
        self.chi=1-2*self.parity[p.cols[:,None]&p.cols]
        self.indices=[np.flatnonzero(p.inv==i) for i in range(len(p.flips))]
        self.p=p

    def matrix(self,column_sets):
        p=self.p
        cols=[];data=[];width=[]
        for js,ix in zip(column_sets,self.indices):
            if len(js):
                cols.append(np.tile(ix,len(js)))
                data.append(self.chi[js[:,None],p.z[ix]].ravel())
                width.append(np.full(len(js),len(ix),dtype=np.int32))
        if not cols: return csr_matrix((0,len(p.words)))
        ptr=np.r_[0,np.cumsum(np.concatenate(width))]
        return csr_matrix((np.concatenate(data).astype(float),np.concatenate(cols),ptr),
                          shape=(len(ptr)-1,len(p.words)))


class FastCut(CutForms):
    def __init__(self,b,cut):
        p=b.p
        representatives=[]
        for i,rows in enumerate(p.rows):
            js=p.cols[cut[rows,p.cols]]
            if len(js):
                z=p.z[b.indices[i]]
                key=np.zeros(len(js),int)
                for v in phase_basis(z^z[0]):
                    key=2*key+b.parity[js&v]
                _,first=np.unique(key,return_index=True)
                js=js[first]
            representatives.append(js)
        sizes=np.array(list(map(len,representatives)))
        self.active=np.flatnonzero(sizes)
        self.starts=(np.cumsum(sizes)-sizes)[self.active]
        self.counts=np.array(list(map(len,b.indices)))[self.active]
        self.matrix=b.matrix(representatives)
        self.inv=p.inv


class FastBlocks(LowerTriangles):
    def __init__(self,b,groups):
        by_size=defaultdict(list)
        for g in groups: by_size[len(g)].append(g)
        xs=[];js=[];targets=[];batches=[]
        start=0
        for width,group in by_size.items():
            g=np.array(group)
            i,j=np.tril_indices(width)
            xs.append((g[:,i]^g[:,j]).ravel())
            js.append(g[:,j].ravel())
            targets.append((start+np.arange(len(g))[:,None]*width**2+i*width+j).ravel())
            end=start+len(g)*width**2
            batches.append((start,end,len(g),width))
            start=end
        x,j,t=map(np.concatenate,(xs,js,targets))
        index=[np.flatnonzero(x==v) for v in b.p.flips]
        self.targets=t[np.concatenate(index)]
        self.map=b.matrix([j[e] for e in index])
        self.buf=np.zeros(start)
        self.batches=batches

class FastDirect(Direct):
    def compile(self):
        b=FormBuilder(self.p)
        self.batch=FastBlocks(b,self.groups)
        if not self.known: self.cert=FastCut(b,self.cut)
