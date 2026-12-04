"""Track a complete spectrum along an affine matrix pencil with interval residual checks."""
from bisect import bisect_left
from dataclasses import dataclass
from scipy.optimize import linear_sum_assignment
from cohort import WIDTH,np
from experiment import matrix

UNIT=2.**-53
LIMIT=1e-9


@dataclass
class Segment:
    lo: float
    hi: float
    left: np.ndarray
    right: np.ndarray
    q: np.ndarray
    u: np.ndarray
    upper: float
    rounding: float


class SpectralCurve:
    max_depth=6
    cluster_width=0.

    def align_node(self,reference,node,t):
        d,q,res,orth=node
        overlap=reference.T@q
        rows,order=linear_sum_assignment(-abs(overlap))
        q=q[:,order]*np.where(overlap[rows,order]<0,-1.,1.)
        d=d[order]
        if self.cluster_width:
            idx=np.argsort(d,kind='stable')
            gaps=np.diff(d[idx])
            if np.any(gaps<=self.cluster_width):
                for group in np.split(idx,np.flatnonzero(gaps>self.cluster_width)+1):
                    if len(group)>1 and np.ptp(d[group])<=self.cluster_width:
                        left,_,right=np.linalg.svd(q[:,group].T@reference[:,group],full_matrices=False)
                        q[:,group]=q[:,group]@(left@right)
                res=np.linalg.norm((self.h+t*self.v)@q-q*d)
                orth=np.linalg.norm(q.T@q-np.eye(len(q)))
        return d,q,res,orth

    def __init__(self,p,width=WIDTH,*,direction=None):
        self.h=matrix(p,p['h'],p['g'])
        self.v=matrix(p,p['h'] if direction is None else direction,np.zeros_like(p['g']))
        self.e=p['e']
        self.construct(width)

    def construct(self,width):
        self.width=width
        self.ends=[]
        self.segments=[]
        norm=np.linalg.norm
        n=len(self.h)
        # Frobenius roundoff allowance for endpoint residual GEMMs, affine
        # assembly, and the mixed coefficient. Dyadic replay checks the bounds independently.
        scale=norm(self.h)+width*norm(self.v)+1
        pad=12*n*np.sqrt(n)*UNIT*scale
        orth_pad=12*n*n*UNIT
        def node(t):
            m=self.h+t*self.v
            d,q=np.linalg.eigh(m)
            return d,q,norm(m@q-q*d),norm(q.T@q-np.eye(n))
        def visit(lo,hi,left,right,depth):
            d,q,res,orth=left
            f,u,other,orth_u=self.align_node(q,right,hi)
            dq=u-q
            mixed=(hi-lo)*(self.v@dq)-dq*(f-d)
            floor2=1-max(orth,orth_u)-norm(dq)**2/4-orth_pad
            rounding=16*UNIT*(max(abs(d).max(),abs(f).max())+abs(self.e)+1.)
            upper=((max(res,other)+norm(mixed)/4+pad)/np.sqrt(floor2)+rounding
                   if floor2>0 else float('inf'))
            if upper>LIMIT and depth<self.max_depth:
                mid=(lo+hi)*.5
                center=node(mid)
                visit(lo,mid,left,center,depth+1)
                visit(mid,hi,center,right,depth+1)
                return
            self.ends.append(hi)
            self.segments.append(Segment(lo,hi,d,f,q,u,upper,rounding) if upper<=LIMIT else None)
        visit(-width,width,node(-width),node(width),0)

    def values(self,t,e):
        if not -self.width<=t<=self.width or e!=self.e:
            raise ValueError('query outside the verified family')
        seg=self.segments[bisect_left(self.ends,t)]
        if seg is None:
            return np.linalg.eigvalsh(self.h+t*self.v)+e
        s=(t-seg.lo)/(seg.hi-seg.lo)
        return np.sort(seg.left+s*(seg.right-seg.left))+e
