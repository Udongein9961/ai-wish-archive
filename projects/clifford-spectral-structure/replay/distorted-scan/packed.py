"""Evaluate the retained sectors without scattering a full square matrix on reuse."""
from common import check_lock
from collections import defaultdict
from gather import Boundary
from scan import Layout,group_ids,sectors
import numpy as np


class PackedBlocks:
    def __init__(self,p,groups):
        rank=np.full(p.size,-1)
        rank[p.flips]=np.arange(len(p.flips))
        by_size=defaultdict(list)
        for g in groups:
            by_size[len(g)].append(g)
        self.batches=[]
        indices=[]
        offset=0
        for width,gs in by_size.items():
            g=np.array(gs)
            flip=rank[g[:,:,None]^g[:,None,:]]
            indices.append(np.where(flip>=0,flip*p.size+g[:,None,:],-1).ravel())
            end=offset+len(gs)*width**2
            self.batches.append((offset,end,len(gs),width))
            offset=end
        indices=np.concatenate(indices)
        self.dst=np.flatnonzero(indices>=0)
        self.src=indices[self.dst]
        self.buf=np.zeros(len(indices))

    def spectrum(self,w):
        self.buf[self.dst]=w.ravel()[self.src]
        values=[]
        for lo,hi,count,width in self.batches:
            a=self.buf[lo:hi]
            values.append(a if width==1 else np.linalg.eigvalsh(a.reshape(count,width,width)).ravel())
        return np.sort(abs(np.concatenate(values)))


class Packed:
    def __init__(self):
        self.words=self.groups=None

    def compile(self,p):
        self.batch=PackedBlocks(p,self.groups)
        self.boundary=Boundary(p,self.cut)

    def partition(self,p,gs):
        self.groups=gs
        ids=group_ids(gs,p.size)
        self.cut=ids[:,None]!=ids
        self.compile(p)

    def step(self,s):
        changed=self.words!=s['terms'].keys()
        if changed:
            self.plan=Layout(s)
            self.words=set(s['terms'])
        p=self.plan
        c=p.coefficients(s)
        w=p.synthesize(c)
        if self.groups is not None:
            if changed: self.compile(p)
            self.b=self.boundary.bound(c,w)
            if self.b<=1e-10:
                return self.batch.spectrum(w),'bound',changed
        h=p.scatter(w)
        self.partition(p,sectors(abs(h)>2**-42*max(1.,abs(h).max())/p.size))
        self.b=self.boundary.bound(c,w)
        if self.b>1e-10:
            self.partition(p,[p.cols])
            self.b=0.
        return self.batch.spectrum(w),'build',changed
