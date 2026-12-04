"""Certify orbital parity over a continuous field interval, then solve distinct spectra."""
from bisect import bisect_left
from certificate import BUDGET,UROUND,interval,norms,witness
from operators import blocks,cistring,np,propose
from csf import TotalSpin
from scipy.sparse import coo_matrix


class Coverage:
    def __init__(self,h0,h1,mask,width,depth=4,budget=BUDGET):
        self.budget=budget
        self.leaves=[]
        self.nodes={}
        p0,p1 = blocks(h0,mask),blocks(h1,mask)
        rounding = 8*UROUND*(norms(h0)[1]+width*norms(h1)[1])
        def node(t):
            if t not in self.nodes:
                pt = tuple(a+t*b for a,b in zip(p0,p1,strict=True))
                self.nodes[t] = pt,witness(*pt)[0]
            return self.nodes[t]
        def visit(lo,hi,remaining):
            left,x = node(lo)
            right,y = node(hi)
            bound = interval(left,right,x,y)+rounding
            if bound<=budget or remaining==0:
                self.leaves.append((lo,hi,bound))
                return
            mid = (lo+hi)/2
            visit(lo,mid,remaining-1)
            visit(mid,hi,remaining-1)
        visit(-width,width,depth)
        self.ends = [v[1] for v in self.leaves]
        self.count = len(self.nodes)
        self.nodes.clear()

    def allowed(self,t):
        if not self.leaves[0][0]<=t<=self.ends[-1]:
            return False
        return bool(self.leaves[bisect_left(self.ends,t)][2]<=self.budget)


def exchange_maps(ix,side):
    partner = (ix%side)*side+ix//side
    assert np.array_equal(np.sort(partner),ix)
    perm = np.searchsorted(ix,partner)
    ids = np.arange(len(ix))
    fixed = ids[ids==perm]
    first = ids[ids<perm]
    rows = np.arange(len(first))
    vals = np.full(len(first),1/np.sqrt(2))
    for sign in (1,-1):
        i = np.r_[rows,rows]
        j = np.r_[first,perm[first]]
        v = np.r_[vals,sign*vals]
        length = len(first)
        if sign==1:
            i = np.r_[i,len(first)+np.arange(len(fixed))]
            j = np.r_[j,fixed]
            v = np.r_[v,np.ones(len(fixed))]
            length += len(fixed)
        if length:
            yield coo_matrix((v,(i,j)),shape=(length,len(ix))).tocsr()


def spin_parts(p,h0,h1,indices,mode):
    strings = [cistring.make_strings(range(len(p['h'])),p[k]) for k in ('a','b')]
    spin = TotalSpin(len(p['h']),*strings) if mode=='csf' else None
    result=[]
    for ix in indices:
        a,b = h0[np.ix_(ix,ix)],h1[np.ix_(ix,ix)]
        if mode=='none':
            result.append((a,b))
        else:
            maps = spin.build(ix) if spin else exchange_maps(ix,len(strings[0]))
            for u in maps:
                result.append((u@(u@a).T,u@(u@b).T))
    return result


def assignment(p,source,bit=4):
    if source=='auto':
        return propose(p,'raw')[3]
    # In the D2h convention of this archive, bit 4 distinguishes g and u.
    proj = p['projectors']
    operation=sum((-1 if i&bit else 1)*pr for i,pr in enumerate(proj))
    signs = np.diag(operation)<0
    mask = sum(int(x)<<i for i,x in enumerate(signs))
    a,b = [cistring.make_strings(range(len(signs)),p[k]) for k in ('a','b')]
    return (np.bitwise_count((a[:,None]^b).ravel() & mask)%2).astype(bool)
