"""Carry crossing levels as small symmetric matrix polynomials in a common basis."""
from bisect import bisect_left
from dataclasses import dataclass
from scipy.sparse.csgraph import connected_components
from quadratic_curve import SubspaceCurve,coefficients
from spectral_curve import LIMIT,UNIT,np


@dataclass
class BlockSegment:
    lo: float
    hi: float
    matrices: tuple
    vectors: tuple
    groups: list
    packs: list
    upper: float


def components(graph):
    n,tags=connected_components(graph,directed=False)
    return [np.flatnonzero(tags==k) for k in range(n)]


def rotate_endpoint(h,d,q,reference,groups):
    projected=np.diag(d)
    q=q.copy()
    for g in groups:
        if len(g)>1:
            left,_,right=np.linalg.svd(q[:,g].T@reference[:,g],full_matrices=False)
            rot=left@right
            q[:,g]=q[:,g]@rot
            block=rot.T@(d[g,None]*rot)
            projected[np.ix_(g,g)]=(block+block.T)*.5
    res=np.linalg.norm(h@q-q@projected)
    return projected,q,res


def pack(center,first,second,groups):
    batches=[]
    for size in sorted(set(map(len,groups))):
        ix=np.array([g for g in groups if len(g)==size])
        arrays=[m[ix[:,:,None],ix[:,None,:]] for m in (center,first,second)]
        if size==1:
            arrays=[a[:,0,0] for a in arrays]
        batches.append((size,*arrays))
    return batches


class ClusterPencil(SubspaceCurve):
    mixing=.001
    block_limit=8

    def construct(self,width,*,window=None,node_cache=None,interval_cache=None,collect=False):
        self.width=width
        self.domain=(-width,width) if window is None else window
        if not -width<=self.domain[0]<self.domain[1]<=width:
            raise ValueError('invalid fitting interval')
        self.ends=[]
        self.segments=[]
        self.nodes=0
        norm=np.linalg.norm
        n=len(self.h)
        pad=20*n*np.sqrt(n)*UNIT*(norm(self.h)+width*norm(self.v)+1.)

        def node(t):
            if node_cache is not None and t in node_cache:
                return node_cache[t]
            self.nodes+=1
            result=np.linalg.eigh(self.h+t*self.v)
            if collect and node_cache is not None:
                node_cache[t]=result
            return result

        def fit(lo,hi,left,center,right):
            mid=(lo+hi)*.5
            d,q=center
            a,u,_,_=self.align_node(q,(*left,0.,0.),lo)
            b,w,_,_=self.align_node(q,(*right,0.,0.),hi)
            mixing=np.maximum(abs(q.T@u),abs(q.T@w))
            groups=components(mixing>self.mixing)
            sizes=list(map(len,groups))
            accepted=None
            if max(sizes)<=self.block_limit:
                ma,u,ra=rotate_endpoint(self.h+lo*self.v,a,u,q,groups)
                mb,w,rb=rotate_endpoint(self.h+hi*self.v,b,w,q,groups)
                md=np.diag(d)
                d1,d2=coefficients(ma,md,mb)
                q1,q2=coefficients(u,q,w)
                rc=norm((self.h+mid*self.v)@q-q*d)
                cubic=(hi-lo)*.5*(self.v@q2)-q1@d2-q2@d1
                floor=1-norm(q.T@q-np.eye(n))-norm(q1)-norm(q2)-12*n*n*UNIT
                num=1.25*max(ra,rb,rc)+.4*norm(cubic)+.25*norm(q2@d2)+pad
                rounding=128*UNIT*(1+abs(self.e)+norm(md)+norm(d1)+norm(d2))
                cap=num/floor+rounding if floor>0 else float('inf')
                if cap<LIMIT:
                    accepted=BlockSegment(lo,hi,(ma,md,mb),(u,q,w),groups,pack(md,d1,d2,groups),cap)
            return accepted

        def visit(lo,hi,left,right,depth):
            mid=(lo+hi)*.5
            center=node(mid)
            key=(lo,hi)
            if interval_cache is not None and key in interval_cache:
                accepted=interval_cache[key]
            else:
                accepted=fit(lo,hi,left,center,right)
                if collect and interval_cache is not None:
                    interval_cache[key]=accepted
            if accepted is None and depth<self.max_depth:
                visit(lo,mid,left,center,depth+1)
                visit(mid,hi,center,right,depth+1)
                return
            self.ends.append(hi)
            self.segments.append(accepted)
        lo,hi=self.domain
        visit(lo,hi,node(lo),node(hi),0)

    def values(self,t,e):
        if not self.domain[0]<=t<=self.domain[1] or e!=self.e:
            raise ValueError('outside verified pencil')
        seg=self.segments[bisect_left(self.ends,t)]
        if seg is None:
            return np.linalg.eigvalsh(self.h+t*self.v)+e
        x=2*((t-seg.lo)/(seg.hi-seg.lo))-1
        roots=[]
        for size,c,f,s in seg.packs:
            m=c+x*(f+x*s)
            if size==1:
                roots.append(m)
            elif size==2:
                mean=(m[:,0,0]+m[:,1,1])*.5
                rad=np.hypot((m[:,0,0]-m[:,1,1])*.5,m[:,0,1])
                roots.extend([mean-rad,mean+rad])
            else:
                roots.append(np.linalg.eigvalsh(m).ravel())
        return np.sort(np.concatenate(roots))+e


class FixedPencil(SubspaceCurve):
    """Constant native-basis graph of both affine coefficients, with a Weyl check."""
    rotate=False

    def construct(self,width):
        self.width=width
        n=len(self.h)
        groups=components((abs(self.h)+width*abs(self.v))>LIMIT/(4*n))
        u=np.eye(n)
        h,v=self.h,self.v
        if self.rotate:
            u=np.column_stack([u[:,g]@np.linalg.eigh(h[np.ix_(g,g)])[1] for g in groups])
            h,v=[(m+m.T)*.5 for m in (u.T@h@u,u.T@v@u)]
            groups=components((abs(h)+width*abs(v))>LIMIT/(4*n))
        tags=np.empty(n,int)
        for j,g in enumerate(groups):
            tags[g]=j
        keep=tags[:,None]==tags
        self.bound=max(np.linalg.norm((self.h+t*self.v)@u-u@((h+t*v)*keep))
                       for t in (-width,width))/(1-np.linalg.norm(u.T@u-np.eye(n)))
        if self.bound>LIMIT/2:
            groups=[np.arange(n)]
            u,h,v=np.eye(n),self.h,self.v
        self.basis=u
        self.transformed=(h,v)
        self.groups=groups
        self.batches=[]
        for size in sorted(set(map(len,groups))):
            ix=np.array([g for g in groups if len(g)==size])
            self.batches.append((h[ix[:,:,None],ix[:,None,:]],v[ix[:,:,None],ix[:,None,:]]))

    def values(self,t,e):
        if not -self.width<=t<=self.width or e!=self.e:
            raise ValueError('outside verified pencil')
        return np.sort(np.concatenate([np.linalg.eigvalsh(h+t*v).ravel() for h,v in self.batches]))+e


class CenterPencil(FixedPencil):
    rotate=True
