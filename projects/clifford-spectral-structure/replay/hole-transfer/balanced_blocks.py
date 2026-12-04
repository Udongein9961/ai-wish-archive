"""Try certified perturbative blocks of a real symmetric affine pencil."""
import numpy as np
from bisect import bisect_left
from balanced_scan import hit
from h6_spin import Packed
from cache_transfer import SPAN, FixedPencil
from quadratic_checks import dyadic,add,subtract,product,trans,upper
from fractions import Fraction


def parts(h,v,groups):
    return [(h[np.ix_(g,g)],v[np.ix_(g,g)]) for g in groups]


def native_solver(f):
    return Packed(parts(f.h,f.v,f.groups))


def partitions(score):
    n=len(score)
    ix,jx=np.triu_indices(n,1)
    weights=score[ix,jx]
    order=np.argsort(-weights,kind='stable')
    parent=list(range(n))
    def root(a):
        while a!=parent[a]:
            parent[a]=parent[parent[a]]
            a=parent[a]
        return a
    changed=False
    for pos,k in enumerate(order):
        i,j=root(ix[k]),root(jx[k])
        if i!=j:
            parent[j]=i
            changed=True
        if pos+1<len(order) and weights[order[pos+1]]==weights[k]:
            continue
        if changed:
            groups={}
            for a in range(n):
                groups.setdefault(root(a),[]).append(a)
            yield tuple(tuple(v) for v in groups.values())
            changed=False
            if len(groups)==1:
                return


def candidates(s,gap,native):
    found={}
    for score in (abs(s),abs(s)/np.maximum(abs(gap),1e-12)):
        for key in partitions(score):
            sizes=list(map(len,key))
            if key not in found and hit(native,sizes):
                found[key]=[np.array(g) for g in key]
    return sorted(found.values(),key=lambda groups:sum(len(g)**3 for g in groups))


class QuadraticBlocks:
    def __init__(self,d,b,c,groups,mid,width):
        self.mid,self.width=mid,width
        self.batches=[]
        for size in sorted(set(map(len,groups))):
            ix=np.array([g for g in groups if len(g)==size])
            indices=(ix[:,:,None],ix[:,None,:])
            self.batches.append((size,d[indices],b[indices],c[indices]))

    def values(self,t,e):
        x=(t-self.mid)/self.width
        vals=[]
        for size,d,b,c in self.batches:
            h=d+x*(b+x*c)
            vals.append(h[:,0,0] if size==1 else np.linalg.eigvalsh(h).ravel())
        return np.sort(np.concatenate(vals))+e


def residual(h,v,u,w,z,d,b,c):
    return (h@u-u@d,h@w+v@u-u@b-w@d,
            h@z+v@w-u@c-w@b-z@d,v@z-w@c-z@b,-z@c)


def attempt(h,v,e,u,energies,s,gap,groups,order):
    n=len(s)
    tags=np.empty(n,int)
    for i,g in enumerate(groups):
        tags[g]=i
    inside=tags[:,None]==tags
    b=s*inside
    mask=(~inside)&(abs(gap)>1e-12)
    k=np.divide(-s,gap,out=np.zeros_like(s),where=mask)
    w=u@k
    c=np.zeros_like(s)
    z=np.zeros_like(u)
    if order==2:
        term=((s+b)@k-k@(s+b))*.5
        term=(term+term.T)*.5
        c=term*inside
        l=k@k*.5+np.divide(-term,gap,out=np.zeros_like(s),where=mask)
        z=u@l
    d=np.diag(energies)
    floor=1-np.linalg.norm(u.T@u-np.eye(n))-np.linalg.norm(w)-np.linalg.norm(z)
    if floor<=0:
        return None
    rem=residual(h,v,u,w,z,d,b,c)
    reserve=(1+abs(e)+np.linalg.norm(d)+np.linalg.norm(b)+np.linalg.norm(c))*2**-46
    cap=sum(np.linalg.norm(r) for r in rem)/floor+reserve
    if cap>=8e-10:
        return None
    return (u,w,z,d,b,c),float(cap)


def interval(f,order,lo,hi):
    mid,width=(hi+lo)*.5,(hi-lo)*.5
    h=f.h+mid*f.v
    v=width*f.v
    u=np.eye(len(f.h))
    for g in f.groups:
        ix=np.ix_(g,g)
        u[ix]=np.linalg.eigh(h[ix])[1]
    energies=np.diag(u.T@h@u)
    s=u.T@v@u
    s=(s+s.T)*.5
    gap=energies[:,None]-energies
    native=list(map(len,f.groups))
    trials=candidates(s,gap,native)
    for i,groups in enumerate(trials):
        result=attempt(h,v,f.e,u,energies,s,gap,groups,order)
        if result is not None:
            matrices,cap=result
            return dict(groups=groups,model=matrices,bound=cap,fixed=f,tried=i+1,
                        mid=mid,width=width,lo=lo,hi=hi)
    return None


class OneBatch:
    """First-fit decreasing into equal-size matrices; padding is above all physical roots."""
    def __init__(self,d,b,c,groups,mid,width):
        self.mid,self.width=mid,width
        bins=[]
        sizes=[]
        cap=max(map(len,groups))
        for g in sorted(groups,key=len,reverse=True):
            k=next((i for i,s in enumerate(sizes) if s+len(g)<=cap),len(bins))
            if k==len(bins):
                bins.append([])
                sizes.append(0)
            bins[k].append(g)
            sizes[k]+=len(g)
        self.d,self.b,self.c=np.zeros((3,len(bins),cap,cap))
        sentinel=2+2*np.max((abs(d)+abs(b)+abs(c)).sum(axis=1))
        for i,group in enumerate(bins):
            pos=0
            for g in group:
                sl=slice(pos,pos+len(g))
                for a,out in ((d,self.d),(b,self.b),(c,self.c)):
                    out[i,sl,sl]=a[np.ix_(g,g)]
                pos+=len(g)
            self.d[i,pos:,pos:]=sentinel*np.eye(cap-pos)
        self.keep=np.arange(cap)<np.array(sizes)[:,None]

    def values(self,t,e):
        x=(t-self.mid)/self.width
        return np.sort(np.linalg.eigvalsh(self.d+x*(self.b+x*self.c))[self.keep])+e


class Windowed:
    def __init__(self,rows):
        self.ends=[row['hi'] for row,_ in rows]
        self.solvers=[solver for _,solver in rows]

    def values(self,t,e):
        if not -SPAN<=t<=SPAN:
            raise ValueError('parameter outside certified window')
        return self.solvers[bisect_left(self.ends,t)].values(t,e)


def discover(p,order=2,depth=0,batch=True,direction=None):
    f=FixedPencil(p,SPAN,direction=p['h'] if direction is None else direction)
    leaves=[]
    visits=[]
    def visit(lo,hi,level):
        row=interval(f,order,lo,hi)
        visits.append((lo,hi,row is not None))
        if row is not None:
            leaves.append(row)
            return True
        mid=(lo+hi)*.5
        return level<depth and visit(lo,mid,level+1) and visit(mid,hi,level+1)
    if not visit(-SPAN,SPAN,0):
        return native_solver(f),[],visits
    cls=OneBatch if batch else QuadraticBlocks
    solvers=[(r,cls(*r['model'][3:],r['groups'],r['mid'],r['width'])) for r in leaves]
    return Windowed(solvers),leaves,visits


def certify(info):
    # Replay in the original basis, with the exact product SPAN*V.
    from quadratic_checks import scale
    f=info['fixed']
    mid,width=Fraction(info['mid']),Fraction(info['width'])
    h=add(dyadic(f.h),scale(dyadic(f.v),mid))
    v=scale(dyadic(f.v),width)
    radius=max(abs(Fraction(x)-mid)/width for x in (info['lo'],info['hi']))
    u,w,z,d,b,c=map(dyadic,info['model'])
    groups=info['groups']
    tags=np.empty(len(f.h),int)
    assert sorted(np.concatenate(groups))==list(range(len(tags)))
    for i,g in enumerate(groups):
        tags[g]=i
    for m in info['model'][3:]:
        assert np.array_equal(m,m.T) and not m[tags[:,None]!=tags].any()
    mul=product
    rem=[subtract(mul(h,u),mul(u,d)),
         subtract(add(mul(h,w),mul(v,u)),add(mul(u,b),mul(w,d))),
         subtract(add(mul(h,z),mul(v,w)),add(mul(u,c),add(mul(w,b),mul(z,d)))),
         subtract(mul(v,z),add(mul(w,c),mul(z,b))),mul(z,c)]
    floor=1-upper(subtract(mul(trans(u),u),dyadic(np.eye(len(f.h)))))-radius*upper(w)-radius**2*upper(z)
    assert floor>0
    bound=sum(radius**i*upper(r) for i,r in enumerate(rem))/floor+(1+abs(Fraction(f.e))+sum(map(upper,(d,b,c))))*Fraction(1,2**46)
    assert bound<Fraction(1,10**9)
    return dict(upper=float(bound),rationalUpper=str(bound))
