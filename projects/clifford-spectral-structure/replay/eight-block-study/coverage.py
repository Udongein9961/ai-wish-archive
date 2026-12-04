"""Match the intact block solver to the native determinant family on an entire field interval."""
from model import Model,block_diag,csr_matrix,matrix,np,wedge
from witness import crossing_pairs,make
from bounds import BUDGET,U,induced,inspect_interval,tight
from linear import Checks


def source_link(model,p,v,width):
    native=[matrix(p,p['h'],p['g']),matrix(p,v,np.zeros_like(p['g']))]
    ref=[block_diag(*(sec.h for sec in model.sectors)),block_diag(*(sec.slope for sec in model.sectors))]
    lift=np.kron(wedge(model.q,p['a']),wedge(model.q,p['b']))
    w=model.maps.dot(lift.T).T.copy()
    # Any nonsingular map is admissible. Truncation accelerates the check and is included in R.
    w[abs(w)<1e-13]=0.
    sparse=csr_matrix(w)
    n=len(w)
    gamma=(n+8)*U/(1-(n+8)*U)
    ident=np.eye(n)
    floor=np.sqrt(max(0.,1-induced((sparse.T@sparse).toarray()-ident)-gamma*induced(w)**2))
    errors=[]
    for h,d in zip(native,ref,strict=True):
        center=round(float(np.median(d.diagonal())))
        a,b=h-center*ident,d-center*ident
        r=(sparse.T@a.T).T-sparse@b
        bound=induced(r)+gamma*(induced(a)+induced(b))*induced(w)
        bound+=8*U*(induced(h)+induced(d)+2*abs(center))*induced(w)
        errors.append(bound)
    bound=(errors[0]+width*errors[1])/floor if floor>0 else float('inf')
    return dict(bound=float(bound)*(1+32*U),floor=float(floor),terms=errors),w,native,ref


def direct(sec,width):
    # For affine matrix difference, convexity suffices; subtraction errors of the
    # almost-equal stored coefficients scale with their difference.
    v=sec.h-sec.d
    slope=sec.slope-sec.ds
    pad=16*U*(induced(v)+width*induced(slope))
    return max(induced(v+t*slope) for t in [-width,width])+pad


def sector_coverage(sec,width,limit,degree=1,depth=10,soft=5e-6,fast=True,amplitude=1e-13,crossings=False,*,witness=make):
    first=direct(sec,width)
    if first<limit:
        return dict(route='direct',bound=first,calls=0,leaves=[],nearPairs=0),{}
    cache={}
    leaves=[]
    pairs=0
    leave=crossing_pairs(sec,width) if crossings else None
    checks=Checks(sec,soft,amplitude,leave,witness=witness) if fast and degree==1 else None
    def node(t):
        nonlocal pairs
        if t not in cache:
            q,info=witness(sec,t,soft=soft,amplitude=amplitude,leave=leave)
            pairs=max(pairs,len(info['groups']))
            cache[t]=q
        return cache[t]
    def visit(lo,hi,k):
        mid=(lo+hi)*.5
        grid=[lo,hi] if degree==1 else [lo,mid,hi]
        check=checks.interval(lo,hi) if checks else inspect_interval(sec,lo,hi,[node(t) for t in grid])
        if check['bound']<=limit or k==0:
            leaves.append(dict(lo=lo,hi=hi,**check))
            return check['bound']<=limit
        return visit(lo,mid,k-1) and visit(mid,hi,k-1)
    passed=visit(-width,width,depth)
    if checks:
        cache={t:v.q for t,v in checks.nodes.items()}
        pairs=checks.groups
    return dict(route='covered' if passed else 'rejected',bound=max(x['bound'] for x in leaves),
                calls=len(cache),leaves=leaves,nearPairs=pairs),cache


class Certified:
    def __init__(self,p,v,width=1e-4,depth=10,degree=1,soft=5e-6,fast=True,amplitude=1e-13,crossings=False,*,sector_check=sector_coverage):
        self.model=Model(p,v)
        self.width=width
        self.source,self.w,self.native,self.ref=source_link(self.model,p,v,width)
        self.sectors=[]
        self.nodes=[]
        limit=BUDGET-self.source['bound']
        for sec in self.model.sectors:
            entry,nodes=sector_check(sec,width,limit,degree=degree,depth=depth,soft=soft,
                                     fast=fast,amplitude=amplitude,crossings=crossings)
            self.sectors.append(entry)
            self.nodes.append(nodes)
        self.bound=self.source['bound']+max(e['bound'] for e in self.sectors)
        self.accepted=bool(all(e['route']!='rejected' for e in self.sectors) and self.bound<=BUDGET)

    def values(self,t,scalar=0.):
        if abs(t)>self.width:
            raise ValueError('Field outside verified interval')
        if self.accepted:
            return self.model.values(t,scalar)
        return np.linalg.eigvalsh(self.native[0]+t*self.native[1])+scalar
