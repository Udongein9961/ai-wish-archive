"""Known D2h baselines. Test both a certified pair of sign bits and all eight standard irreps."""
from certificate import BUDGET
from operators import cistring,matrix,np,rotate
from recovery import laboratory
from response import Coverage,assignment,spin_parts


class PointGroup:
    def __init__(self,p,v,width,mode):
        self.coverages=[]
        self.alternatives={}
        if mode=='ao8/csf':
            q,ir=laboratory(p)
            h,g=rotate(p['h'],p['g'],q)
            h0=matrix(p,h,g)
            h1=matrix(p,np.ascontiguousarray(q.T@v@q),np.zeros_like(g))
            a,b=[cistring.make_strings(range(len(h)),p[k]) for k in ('a','b')]
            occupied=(a[:,None]^b).ravel()
            labels=np.bitwise_xor.reduce(((occupied[:,None]>>np.arange(len(h)))&1)*ir,axis=1)
            self.fixed=spin_parts(p,h0,h1,[np.flatnonzero(labels==k) for k in np.unique(labels)],'csf')
            return
        self.fixed=None
        h0=matrix(p,p['h'],p['g'])
        h1=matrix(p,v,np.zeros_like(p['g']))
        ids=np.arange(len(h0))
        inversion=assignment(p,'lab')
        other=assignment(p,'lab',bit=2)
        def branch(key,ix,mask):
            x=np.ix_(ix,ix)
            cover=Coverage(h0[x],h1[x],mask,width,budget=BUDGET/2)
            self.coverages.append(cover)
            if any(b>cover.budget for _,_,b in cover.leaves):
                self.alternatives[key]=spin_parts(p,h0,h1,[ix],'csf')
            return ix[mask],ix[~mask]
        parents=branch('whole',ids,inversion)
        for k,ix in enumerate(parents):
            children=branch(k,ix,other[ix])
            self.alternatives[k,'split']=spin_parts(p,h0,h1,list(children),'csf')

    def values(self,t,scalar):
        if self.fixed is not None:
            parts=self.fixed
        elif self.coverages[0].allowed(t):
            parts=[]
            for k,cover in enumerate(self.coverages[1:]):
                parts.extend(self.alternatives[(k,'split') if cover.allowed(t) else k])
        else:
            parts=self.alternatives['whole']
        return np.sort(np.concatenate([np.linalg.eigvalsh(a+t*b) for a,b in parts]))+scalar
