"""Low-state projectors for symmetric affine pencils, with separated-cluster residual tests."""
from bisect import bisect_left
from fractions import Fraction as F
from math import sqrt

import numpy as np
from scipy.linalg import eigh
from balanced_blocks import discover,certify
from cache_transfer import SPAN
from curve_checks import sqrt_upper
from quadratic_checks import dyadic,product,trans,upper,add,subtract,scale
from spectral_curve import matrix


CLUSTERS=(slice(0,1),slice(1,5))
BUDGET=1e-6


def assemble(p):
    h=matrix(p,p['h'],p['g'])
    v=matrix(p,p.get('direction',p['h']),np.zeros_like(p['g']))
    return h,v


def probe(p):
    # Half the occupation of orbital 0, diagonal in the published determinant ordering.
    o=np.zeros_like(p['h'])
    o[0,0]=.5
    op=matrix(p,o,np.zeros_like(p['g']))
    assert np.array_equal(op,np.diag(op.diagonal())) and set(op.diagonal())<={0.,.5,1.}
    return op.diagonal().copy()


def output(a,b,o):
    amp=(a.T*o)@b if o.ndim==1 else (a.T@o)@b
    return a@a.T,b@b.T,float(np.sum(amp**2))


def orth_output(a,b,o):
    return output(a/np.linalg.norm(a),np.linalg.qr(b,mode='reduced')[0],o)


def low(h):
    return eigh(h,subset_by_index=(0,4),driver='evr',check_finite=False)[1]


class Direct:
    def __init__(self,h,v,o,subset=True):
        self.h,self.v,self.o,self.subset=h,v,o,subset

    def values(self,t):
        h=self.h+t*self.v
        y=low(h) if self.subset else np.linalg.eigh(h)[1][:,:5]
        return output(y[:,:1],y[:,1:],self.o)


class Continuation:
    """Rayleigh-Ritz in the SVD-compressed span of three low-state snapshots."""
    def __init__(self,h,v,o):
        snapshots=np.column_stack([low(h+t*v) for t in (-SPAN,0,SPAN)])
        u,s,_=np.linalg.svd(snapshots,full_matrices=False)
        self.u=u[:,s>s[0]*1e-12]
        self.h,self.v=[self.u.T@(m@self.u) for m in (h,v)]
        self.o=o

    def values(self,t):
        y=self.u@np.linalg.eigh(self.h+t*self.v)[1][:,:5]
        return output(y[:,:1],y[:,1:],self.o)


def minimum_gap(d,sl):
    gaps=[d[sl.stop]-d[sl.stop-1]]
    if sl.start:
        gaps.append(d[sl.start]-d[sl.start-1])
    return min(gaps)


def graph_model(d,u,s,sl,degree):
    ids=np.arange(len(d))[sl]
    outside=np.delete(np.arange(len(d)),ids)
    gap=d[outside,None]-d[ids]
    if np.min(abs(gap))<1e-12:
        return None
    a=s[np.ix_(ids,ids)]
    b=s[np.ix_(outside,ids)]
    c=s[np.ix_(outside,outside)]
    xs=[]
    for j in range(1,degree+1):
        rhs=-b if j==1 else xs[-1]@a-c@xs[-1]
        for i in range(1,j-1):
            rhs+=xs[i-1]@(b.T@xs[j-2-i])
        xs.append(rhs/gap)
    return ([u[:,sl]]+[u[:,outside]@x for x in xs],
            [np.diag(d[sl]),a]+[b.T@x for x in xs])


def interp_model(nodes,sl):
    dm,um=nodes[1]
    ys,bs=[],[]
    for k,(d,u) in enumerate(nodes):
        q=u[:,sl]
        rot=np.eye(q.shape[1])
        if k!=1:
            l,_,r=np.linalg.svd(q.T@um[:,sl],full_matrices=False)
            rot=l@r
        ys.append(q@rot)
        bs.append(rot.T@(d[sl,None]*rot))
    def coeff(arr):
        l,m,r=arr
        return [m,(r-l)*.5,((r-m)+(l-m))*.5]
    return coeff(ys),coeff(bs)


def polynomial(coeff,x):
    ans=coeff[-1]
    for m in reversed(coeff[:-1]):
        ans=m+x*ans
    return ans


def spectral_upper(m):
    return min(np.linalg.norm(m),sqrt(np.linalg.norm(m,1)*np.linalg.norm(m,np.inf)))


def root_anchor(h,v,mid,width):
    hc=h+mid*v
    d,u=np.linalg.eigh(hc)
    # Remove a common energy slope in both the exact and reduced equations.
    shift=float(np.rint(np.mean(v.diagonal())))
    vc=v-shift*np.eye(len(h))
    return dict(h=h,v=v,hc=hc,step=width*vc,mid=mid,width=width,d=d,u=u,shift=shift)


def norms(a,model,sl,exact,rad=1):
    """Index gap at the center, spectral shifts, F conditioning, and rectangular residual."""
    ys,bs=model
    h,v,d,u=a['hc'],a['step'],a['d'],a['u']
    if exact:
        h=add(dyadic(a['h']),scale(dyadic(a['v']),F(a['mid'])))
        v=scale(subtract(dyadic(a['v']),dyadic(a['shift']*np.eye(len(d)))),F(a['width']))
        mul,plus,minus,tr,bound=product,add,subtract,trans,upper
        ys,bs=list(map(dyadic,ys)),list(map(dyadic,bs))
        ident=dyadic(np.eye(sl.stop-sl.start))
        zero=dyadic(np.zeros((len(d),sl.stop-sl.start)))
        diag=dyadic(np.diag(d[sl]))
        rad=F(rad)
    else:
        mul,plus,minus,tr,bound=np.matmul,np.add,np.subtract,np.transpose,np.linalg.norm
        ident=np.eye(sl.stop-sl.start)
        zero=np.zeros((len(d),sl.stop-sl.start))
        diag=np.diag(d[sl])
    # Compute the residual polynomial in the original determinant basis.
    numerator=0
    for k in range(len(ys)+len(bs)-1):
        term=mul(h,ys[k]) if k<len(ys) else zero
        if 0<k<=len(ys):
            term=plus(term,mul(v,ys[k-1]))
        for j in range(max(0,k-len(bs)+1),min(k+1,len(ys))):
            term=minus(term,mul(ys[j],bs[k-j]))
        # upper() bounds the spectral norm. Convert to a Frobenius bound below.
        numerator+=rad**k*bound(term)
    floor=1-bound(minus(mul(tr(ys[0]),ys[0]),ident))
    floor-=sum(rad**j*bound(y) for j,y in enumerate(ys[1:],1))
    if exact:
        g=min(F(d[i])-F(d[i-1]) for i in (sl.start,sl.stop) if i)
        rank_factor=sqrt_upper(F(sl.stop-sl.start))
    else:
        g=minimum_gap(d,sl)
        rank_factor=sqrt(sl.stop-sl.start)
    drift=bound(v) if exact else spectral_upper(v)
    gap=g-a['anchorError']-rad*drift-bound(minus(bs[0],diag))
    gap-=sum(rad**j*bound(b) for j,b in enumerate(bs[1:],1))
    if gap<=0 or floor<=0:
        return None
    return numerator*rank_factor/(floor*gap)


def anchor_error(a,exact):
    d,u=a['d'],a['u']
    if not exact:
        return np.linalg.norm(a['hc']@u-u*d)/(1-np.linalg.norm(u.T@u-np.eye(len(d))))+1e-12
    h=add(dyadic(a['h']),scale(dyadic(a['v']),F(a['mid'])))
    u=dyadic(u)
    floor=1-upper(subtract(product(trans(u),u),dyadic(np.eye(len(d)))))
    assert floor>0
    return upper(subtract(product(h,u),product(u,dyadic(np.diag(d)))))/floor


def test_bounds(a,models,exact,rad=1):
    a['anchorError']=anchor_error(a,exact)
    if any(m is None for m in models):
        return None
    vals=[norms(a,m,sl,exact,rad) for m,sl in zip(models,CLUSTERS,strict=True)]
    if any(v is None for v in vals):
        return None
    return [*vals,2*vals[0]+vals[1]]


class Frames(Direct):
    def __init__(self,h,v,o,method,max_depth=3):
        super().__init__(h,v,o)
        self.ends,self.rows=[],[]
        nodes={}
        def node(t):
            if t not in nodes:
                nodes[t]=np.linalg.eigh(h+t*v)
            return nodes[t]
        def visit(lo,hi,depth):
            mid,width=(hi+lo)*.5,(hi-lo)*.5
            a=root_anchor(h,v,mid,width)
            d,u=a['d'],a['u']
            nodes[mid]=(d,u)
            s=u.T@(a['step']@u)
            if method=='interp':
                values=[node(lo),(d,u),node(hi)]
                models=[interp_model(values,sl) for sl in CLUSTERS]
                # The fitted small matrices contain the original scalar slope.
                for _,bs in models:
                    bs[1]-=width*a['shift']*np.eye(len(bs[1]))
            else:
                models=[graph_model(d,u,s,sl,method) for sl in CLUSTERS]
            caps=test_bounds(a,models,False)
            if caps is not None and max(caps)<BUDGET*.8:
                row=(a,models,lo,hi)
            elif depth<max_depth:
                visit(lo,mid,depth+1)
                visit(mid,hi,depth+1)
                return
            else:
                row=None
            self.ends.append(hi)
            self.rows.append(row)
        visit(-SPAN,SPAN,0)

    def values(self,t):
        row=self.rows[bisect_left(self.ends,t)]
        if row is None:
            return super().values(t)
        a,models,_,_=row
        x=(t-a['mid'])/a['width']
        return orth_output(polynomial(models[0][0],x),polynomial(models[1][0],x),self.o)

    def audit(self):
        checks=[]
        for row in self.rows:
            if row is None:
                checks.append(None)
                continue
            a,models,lo,hi=row
            rad=max(abs(F(t)-F(a['mid']))/F(a['width']) for t in (lo,hi))
            caps=test_bounds(a,models,True,rad)
            assert caps is not None and max(caps)<F(1,10**6)
            checks.append([str(v) for v in caps])
        return checks


def old_bounds(a,eps,exact,rad):
    d=a['d']
    if exact:
        step=scale(subtract(dyadic(a['v']),dyadic(a['shift']*np.eye(len(d)))),F(a['width']))
        drift=rad*upper(step)
    else:
        drift=rad*min(np.linalg.norm(a['step']),np.linalg.norm(a['step'],np.inf))
    base=anchor_error(a,exact)
    vals=[]
    for sl in CLUSTERS:
        g=min((F(d[i])-F(d[i-1]) if exact else d[i]-d[i-1]) for i in (sl.start,sl.stop) if i)
        gap=g-2*(base+drift)-eps
        if gap<=0:
            return None
        rank=sl.stop-sl.start
        vals.append(eps*(sqrt_upper(F(rank)) if exact else sqrt(rank))/gap)
    return [*vals,2*vals[0]+vals[1]]


class Lifted(Direct):
    """Recover the two physical subspaces from the previous certified block models."""
    def __init__(self,p,o):
        v=p.get('direction',p['h'])
        _,leaves,_=discover(p,2,3,direction=v)
        if leaves:
            fixed=leaves[0]['fixed']
            super().__init__(fixed.h,fixed.v,o)
        else:
            super().__init__(*assemble(p),o)
        self.ends=[]
        self.rows=[]
        for row in leaves:
            self.ends.append(row['hi'])
            a=root_anchor(self.h,self.v,row['mid'],row['width'])
            rad=max(abs(t-row['mid'])/row['width'] for t in (row['lo'],row['hi']))
            caps=old_bounds(a,row['bound'],False,rad)
            if caps is None or max(caps)>=BUDGET*.8:
                self.rows.append(None)
                continue
            # Solve every block, keeping the original block coordinates for lifting.
            _,_,_,d,b,c=row['model']
            packs=[]
            for n in sorted(set(map(len,row['groups']))):
                ix=np.array([g for g in row['groups'] if len(g)==n])
                sub=(ix[:,:,None],ix[:,None,:])
                packs.append((ix,d[sub],b[sub],c[sub]))
            self.rows.append((row,a,packs))
        if not leaves:
            self.ends,self.rows=[SPAN],[None]

    def values(self,t):
        data=self.rows[bisect_left(self.ends,t)]
        if data is None:
            return super().values(t)
        row,a,packs=data
        x=(t-a['mid'])/a['width']
        u,w,z=row['model'][:3]
        vec=np.zeros_like(u)
        ds=np.empty(len(u))
        for ix,d,b,c in packs:
            vals,cols=np.linalg.eigh(d+x*(b+x*c))
            ds[ix]=vals
            vec[ix[:,:,None],ix[:,None,:]]=cols
        chosen=vec[:,np.argsort(ds)[:5]]
        state=(u+x*(w+x*z))@chosen
        return orth_output(state[:,:1],state[:,1:],self.o)

    def audit(self):
        result=[]
        for data in self.rows:
            if data is None:
                result.append(None)
                continue
            row,a,_=data
            eps=F(certify(row)['rationalUpper'])
            rad=max(abs(F(t)-F(row['mid']))/F(row['width']) for t in (row['lo'],row['hi']))
            caps=old_bounds(a,eps,True,rad)
            assert caps is not None and max(caps)<F(1,10**6)
            result.append([str(v) for v in caps])
        return result
