"""Three-node polynomial witnesses for all levels of an affine Hermitian pencil."""
from bisect import bisect_left
from dataclasses import dataclass
from spectral_curve import SpectralCurve, LIMIT, UNIT, np


@dataclass
class QuadraticSegment:
    lo: float
    hi: float
    values: tuple
    vectors: tuple
    first: np.ndarray
    second: np.ndarray
    upper: float
    correction: np.ndarray | None = None


def coefficients(left,center,right):
    return .5*(right-left), .5*((right-center)+(left-center))


class QuadraticCurve(SpectralCurve):
    max_depth=5
    repair=False

    def construct(self,width):
        self.width=width
        self.ends=[]
        self.segments=[]
        self.nodes=0
        n=len(self.h)
        eye=np.eye(n)
        norm=np.linalg.norm
        pad=16*n*np.sqrt(n)*UNIT*(norm(self.h)+width*norm(self.v)+1)
        orth_pad=12*n*n*UNIT
        def node(t):
            self.nodes+=1
            h=self.h+t*self.v
            d,q=np.linalg.eigh(h)
            return d,q,norm(h@q-q*d),norm(q.T@q-eye)

        def visit(lo,hi,left,right,depth):
            mid=(lo+hi)*.5
            center=node(mid)
            d,q,_,orth=center
            a,u,left_error,_=self.align_node(q,left,lo)
            b,w,right_error,_=self.align_node(q,right,hi)
            q1,q2=coefficients(u,q,w)
            d1,d2=coefficients(a,d,b)
            cubic=((hi-lo)*.5)*(self.v@q2)-q1*d2-q2*d1
            quartic=-q2*d2
            num=1.25*max(left_error,center[2],right_error)+.4*norm(cubic)+.25*norm(quartic)+pad
            floor=1-orth-orth_pad-norm(q1)-norm(q2)
            rounding=64*UNIT*(max(abs(a).max(),abs(b).max(),abs(d).max())+abs(self.e)+1)
            cap=num/floor+rounding if floor>0 else float('inf')
            if cap>LIMIT and depth<self.max_depth:
                visit(lo,mid,left,center,depth+1)
                visit(mid,hi,center,right,depth+1)
                return
            correction=None
            if cap>LIMIT and self.repair:
                # Cancel the off-diagonal cubic residual by changing only the witness.
                gap=d[:,None]-d
                inverse=np.divide(1.,gap,out=np.zeros_like(gap),where=abs(gap)>LIMIT)
                correction=-q@((q.T@cubic)*inverse)
                hmid=self.h+mid*self.v
                c=cubic+hmid@correction-correction*d
                b4=quartic+((hi-lo)*.5)*(self.v@correction)-correction*d1
                b5=-correction*d2
                floor-=.385*norm(correction)
                num=(1.25*max(left_error,center[2],right_error)+.385*norm(c,2)
                     +.25*norm(b4,2)+.385*norm(b5,2)+pad*(1+norm(correction)))
                cap=num/floor+rounding if floor>0 else float('inf')
            self.ends.append(hi)
            self.segments.append(QuadraticSegment(lo,hi,(a,d,b),(u,q,w),d1,d2,cap,correction)
                                 if cap<=LIMIT else None)
        visit(-width,width,node(-width),node(width),0)

    def values(self,t,e):
        if not -self.width<=t<=self.width or e!=self.e:
            raise ValueError('query outside the verified family')
        seg=self.segments[bisect_left(self.ends,t)]
        if seg is None:
            return np.linalg.eigvalsh(self.h+t*self.v)+e
        x=2*((t-seg.lo)/(seg.hi-seg.lo))-1
        return np.sort(seg.values[1]+x*(seg.first+x*seg.second))+e


class SubspaceCurve(QuadraticCurve):
    """Align bases across spectral clusters within one percent of the error budget."""
    cluster_width=.01*LIMIT


class SubspaceLinear(SpectralCurve):
    cluster_width=SubspaceCurve.cluster_width


class RepairedCurve(SubspaceCurve):
    repair=True
