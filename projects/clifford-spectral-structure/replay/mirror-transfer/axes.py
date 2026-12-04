"""Reflection candidates and independent rational certificates in the odd/odd sector."""
from source_windows import np, STATES, BUDGET
from fractions import Fraction
from scipy.spatial.transform import Rotation
from math import pi


def spin_order():
    indices=[];phases=[]
    for x in STATES:
        occ=[i for i in range(6) if int(x)&(1<<(5-i))]
        a=[i//2 for i in occ if i%2==0];b=[i//2 for i in occ if i%2]
        indices.append((a[0] if len(a)==1 else 3)*4+(b[0] if len(b)==1 else 3))
        phases.append((-1)**sum(j<i for i in a for j in b))
    p=np.argsort(indices)
    return p,np.array(phases)[p]


ORDER,SIGNS=spin_order()
SINGLE=np.array([0,1,2,4,5,6,8,9,10])
ALPHA=np.array([3,7,11])
EYE=np.eye(3)
UROUND=np.finfo(float).eps


def tensor_order(h):
    return h[np.ix_(ORDER,ORDER)]*SIGNS[:,None]*SIGNS


def lift(o,det):
    block=np.zeros((4,4),dtype=o.dtype)
    block[:3,:3]=o;block[3,3]=det
    return np.kron(block,block)


def mirror(axis):
    v=np.asarray(axis)
    return lift(np.eye(3,dtype=int)-2*np.outer(v,v)/(v@v),-1)


def commutator(h,r):
    a=h@r
    return a-a.T


def rational(v):
    return np.array([Fraction(float(t)) for t in v],dtype=object)


def exact_bounds(h,axis):
    c=abs(commutator(h,mirror(rational(axis))))
    return max(c.ravel())/2,max(c.sum(1))/2


def eigenspace_blocks(h,axis):
    v=np.asarray(axis,dtype=float);v=v/np.linalg.norm(v)
    # A single Householder factor sends the third coordinate to the requested line.
    target=v.copy()
    if target[2]<0: target=-target
    w=target.copy();w[2]+=1
    o=np.eye(3)-2*np.outer(w,w)/(w@w)
    u=lift(o,-1)
    signs=np.kron([1,1,-1,-1],[1,1,-1,-1])
    rot=u.T@h@u
    return [np.linalg.eigvalsh(rot[np.ix_(signs==k,signs==k)]) for k in (1,-1)]


ANGLES=pi*np.arange(5)/5
FOURIER=np.array([np.ones(5),2*np.cos(2*ANGLES),2*np.sin(2*ANGLES),
                  2*np.cos(4*ANGLES),2*np.sin(4*ANGLES)])/5


def plane_candidates(h,u,v):
    # Every commutator entry is a degree-two trigonometric polynomial in 2 theta.
    samples=np.array([commutator(h,mirror(u*np.cos(t)+v*np.sin(t))).ravel() for t in ANGLES])
    c=FOURIER@samples
    lead=np.argmax(np.linalg.norm(c[1:],axis=0))
    center,a,b,p,q=c[:,lead]
    poly=np.array([(p-1j*q)/2,(a-1j*b)/2,center,(a+1j*b)/2,(p+1j*q)/2])
    if not np.any(poly): return
    roots=np.roots(np.trim_zeros(poly,'f'))
    for z in sorted(roots,key=lambda z:abs(abs(z)-1)):
        if abs(z)<1e-12: continue
        phi=float(np.angle(z))
        for _ in range(4):
            co,si=np.cos(phi),np.sin(phi);c2,s2=np.cos(2*phi),np.sin(2*phi)
            f=np.array([1,co,si,c2,s2])@c
            deriv=np.array([0,-si,co,-2*s2,2*c2])@c
            dd=deriv@deriv
            if dd<1e-29: break
            step=float(np.clip((deriv@f)/dd,-.25,.25))
            phi-=step
            if abs(step)<1e-15: break
        yield u*np.cos(phi/2)+v*np.sin(phi/2)


def covariants(h):
    yield h[np.ix_(ALPHA,ALPHA)]
    ab=h[np.ix_(SINGLE,SINGLE)].reshape(3,3,3,3)
    yield np.einsum('ibjb->ij',ab)


def find_axis(h,preferred=None):
    centered=h-np.eye(16)*h[0,0]
    norm=float(np.linalg.norm(centered,np.inf))
    checks=0
    def test(v,kind):
        nonlocal checks
        checks+=1
        value=float(np.linalg.norm(commutator(centered,mirror(v)),np.inf)/2)
        # Numerical proposals are certified separately against the original dyadic input.
        if value+256*UROUND*norm<=BUDGET: return dict(axis=np.asarray(v).tolist(),method=kind,checks=checks,score=value)
    if preferred is not None:
        hit=test(preferred,'reuse')
        if hit: return hit
    for v in EYE:
        hit=test(v,'coordinate')
        if hit: return hit
    for index,mat in enumerate(covariants(centered)):
        _,axes=np.linalg.eigh(mat)
        for v in axes.T:
            hit=test(v,f'eigen{index}')
            if hit: return hit
        for a,b in [(0,1),(1,2),(0,2)]:
            for v in plane_candidates(centered,axes[:,a],axes[:,b]):
                hit=test(v,f'plane{index}')
                if hit: return hit
    return dict(axis=None,method='fallback',checks=checks)


def orthogonal_rational(vectors):
    q=vectors.copy()
    if np.linalg.det(q)<0: q[:,0]*=-1
    x,y,z,s=rational(Rotation.from_matrix(q).as_quat())
    skew=np.array([[0,-z,y],[z,0,-x],[-y,x,0]],dtype=object)
    rot=np.eye(3,dtype=int)+2*(s*skew+skew@skew)/(x*x+y*y+z*z+s*s)
    assert np.array_equal(rot.T@rot,np.eye(3))
    return rot


def no_axis_lower(h):
    """Upper-bound the angular cones of a hypothetical mirror, then exclude them."""
    a=h[np.ix_(ALPHA,ALPHA)]
    _,v=np.linalg.eigh(np.asarray(a-a[0,0]*np.eye(3,dtype=int),float))
    q=orthogonal_rational(v)
    small=q.T@a@q;dia=np.diag(small);rho=max(abs(small-np.diag(dia)).sum(1))
    gap=min(abs(dia[i]-dia[j]) for i,j in [(0,1),(1,2),(0,2)])
    hc=h-h[0,0]*np.eye(16,dtype=int)
    cap=max(abs(hc).sum(1))
    lower=min(max(abs(commutator(hc,lift(np.eye(3,dtype=int)-2*np.outer(e,e),-1))).ravel())/2 for e in q.T)
    def excluded(tol):
        d=tol+rho
        return gap>d and lower>tol+4*cap*d/(gap-d)
    lo=Fraction(0);hi=Fraction(1)
    for _ in range(64):
        mid=(lo+hi)/2
        if excluded(mid): lo=mid
        else: hi=mid
    return lo


def all_angles_bound(h,i,j):
    # U(theta)=exp(theta J); differentiating gives the integral commutator bound.
    k=np.zeros((4,4),dtype=int);k[j,i]=1;k[i,j]=-1
    gen=np.kron(k,np.eye(4,dtype=int))+np.kron(np.eye(4,dtype=int),k)
    change=max(abs(h@gen-gen@h).sum(1))
    start=exact_bounds(h,EYE[j])[1]
    return start+Fraction(11,7)*change
