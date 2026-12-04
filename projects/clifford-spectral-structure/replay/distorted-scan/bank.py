"""Try previously seen finer partitions, with an optional one-entry rejection check."""
from common import HERE
from packed import PackedBlocks
from gather import Boundary
from scan import Layout,group_ids,sectors
import numpy as np


class Entry:
    def __init__(self,groups,p):
        ids=group_ids(groups,p.size)
        self.groups=groups
        self.cut=ids[:,None]!=ids
        self.witness=None
        self.compile(p)

    def compile(self,p):
        self.batch=PackedBlocks(p,self.groups)
        self.boundary=Boundary(p,self.cut)
        self.witness=None


class Bank:
    def __init__(self,witness=True):
        self.use_witness=witness
        self.entries=[]
        self.words=None

    def step(self,s):
        changed=self.words!=s['terms'].keys()
        if changed:
            self.plan=Layout(s)
            self.words=set(s['terms'])
            for e in self.entries: e.compile(self.plan)
        p=self.plan
        c=p.coefficients(s)
        w=p.synthesize(c)
        self.skips=0
        for e in self.entries:
            if self.use_witness and e.witness is not None and abs(w.flat[e.witness])>1e-10:
                # A fast veto only. Every acceptance still gets the full upper bound.
                self.skips+=1
                continue
            b=e.boundary.bound(c,w)
            if b<=1e-10:
                event='switch' if self.active is not e else 'bound'
                break
            if self.use_witness and len(e.boundary.ix):
                ix=e.boundary.ix
                e.witness=int(ix[np.argmax(abs(w.ravel()[ix]))])
        else:
            h=p.scatter(w)
            e=Entry(sectors(abs(h)>2**-42*max(1.,abs(h).max())/p.size),p)
            b=e.boundary.bound(c,w)
            if b>1e-10:
                e=Entry([p.cols],p)
                b=0.
            # Keep the current result plus the finest distinct old partition.
            old=next((old for old in self.entries if not np.array_equal(old.cut,e.cut)),None)
            self.entries=sorted([e]+([old] if old is not None else []),key=lambda x:-len(x.groups))
            event='build'
        self.active=e
        self.b=b
        self.cut=e.cut
        self.groups=e.groups
        return e.batch.spectrum(w),event,changed
