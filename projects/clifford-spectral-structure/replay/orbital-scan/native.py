"""Certified block reuse from signed, repeated Slater–Condon matrix elements."""
from inputs import np
from collections import defaultdict
from scipy.sparse import csr_matrix
from scan import sectors,group_ids,physical_groups


class FormTable:
    def __init__(self,det):
        n=det.dim
        self.n=n
        self.spin=physical_groups(n.bit_length()-1)
        mat=det.transform
        mat.sort_indices()
        form_ids={}; indices=[]; weights=[]; ends=[0]
        cells=[];forms=[];signs=[]
        for i,cell in enumerate(det.order):
            a,b=divmod(int(cell),n)
            if a<b: continue
            left,right=mat.indptr[i:i+2]
            if left==right: continue
            col=mat.indices[left:right];val=mat.data[left:right]
            sign=1 if val[0]>0 else -1
            key=tuple(zip(col,sign*val))
            fid=form_ids.get(key)
            if fid is None:
                fid=len(form_ids);form_ids[key]=fid
                indices.extend(col);weights.extend(sign*val);ends.append(len(indices))
            cells.append(cell);forms.append(fid);signs.append(sign)
        self.map=csr_matrix((weights,indices,ends),shape=(len(form_ids),mat.shape[1]))
        self.absmap=abs(self.map)
        self.length=np.diff(self.map.indptr)
        self.cell=np.array(cells)
        self.r,self.c=np.divmod(self.cell,n)
        self.fid=np.array(forms)
        self.sign=np.array(signs,dtype=np.int8)
        self.lookup=np.full(n*n,-1)
        self.lookup[self.cell]=np.arange(len(cells))


class Plan:
    def __init__(self,table,groups):
        self.groups=groups
        n=table.n;ids=group_ids(groups,n)
        self.ids=ids
        cross=ids[table.r]!=ids[table.c]
        outside=table.fid[cross]
        self.out,members=np.unique(outside,return_inverse=True)
        if len(self.out):
            # An off-diagonal element contributes to the absolute row sum at both ends.
            encoded=np.concatenate((table.r[cross],table.c[cross]))*len(self.out)+np.tile(members,2)
            keys,counts=np.unique(encoded,return_counts=True)
            self.mult=np.zeros(len(self.out),int)
            np.maximum.at(self.mult,keys%len(self.out),counts)
            self.round_map=table.absmap[self.out]
            self.guard=4*np.finfo(float).eps*table.length[self.out]
        by_size=defaultdict(list)
        for g in groups: by_size[len(g)].append(g)
        addr=[];dest=[];self.batches=[];start=0
        for width,gs in by_size.items():
            ix=np.asarray(gs)
            i,j=np.tril_indices(width)
            rr,cc=ix[:,i],ix[:,j]
            lookup=table.lookup[np.maximum(rr,cc)*n+np.minimum(rr,cc)]
            active=lookup>=0
            addr.append(lookup[active])
            dest.append((start+np.arange(len(gs))[:,None]*width**2+i*width+j)[active])
            end=start+len(gs)*width**2
            self.batches.append((start,end,len(gs),width));start=end
        address=np.concatenate(addr)
        self.src=table.fid[address];self.sgn=table.sign[address];self.dst=np.concatenate(dest)
        self.buf=np.zeros(start)

    def bound(self,u,v):
        if not len(self.out): return 0.
        error=self.guard*(self.round_map@abs(v))
        total=self.mult@(abs(u[self.out])+error)
        return float(np.nextafter(total*(1+8*np.finfo(float).eps*(len(v)+len(self.out)+1)),np.inf))

    def spectrum(self,u):
        self.buf[self.dst]=self.sgn*u[self.src]
        values=[]
        for l,r,count,w in self.batches:
            a=self.buf[l:r]
            values.append(a if w==1 else np.linalg.eigvalsh(a.reshape(count,w,w)).ravel())
        return np.sort(abs(np.concatenate(values)))


class Native:
    def __init__(self,t,known=False):
        self.t=t;self.plan=None;self.known=known

    def step(self,v):
        t=self.t;u=t.map@v
        if self.known:
            if self.plan is None: self.plan=Plan(t,t.spin)
            self.b=0.
            return self.plan.spectrum(u),'known'
        if self.plan is not None:
            self.b=self.plan.bound(u,v)
            if self.b<=1e-10: return self.plan.spectrum(u),'reuse'
        mask=np.zeros((t.n,t.n),bool)
        keep=abs(u[t.fid])>2**-42*max(1.,np.max(abs(u)))/t.n
        mask[t.r[keep],t.c[keep]]=True
        groups=sectors(mask | mask.T)
        self.plan=Plan(t,groups)
        self.b=self.plan.bound(u,v)
        if self.b>1e-10:
            self.plan=Plan(t,t.spin);self.b=0.
            assert not len(self.plan.out)
        return self.plan.spectrum(u),'build'
