"""Conservative binary64 norm bounds and Bernstein enclosure of an intertwining residual."""
from model import np

U=np.finfo(float).eps/2
BUDGET=1e-9


def induced(a):
    b=abs(a)
    return float(np.sqrt(b.sum(0).max()*b.sum(1).max())*(1+16*max(a.shape)*U))


def tight(a,limit=6):
    """||A||^2 <= ||A.T A||. Repeat squaring, enclosing the norm error of each dot product."""
    bound=induced(a)
    if bound==0:
        return 0.
    if bound<=limit*1e-10:
        return bound
    n=max(a.shape)
    gamma=(n+4)*U/(1-(n+4)*U)
    # Work at unit scale, to avoid underflow in repeated squaring.
    scaled=a/bound
    err=4*U
    degree=1
    for step in range(6):
        size=induced(scaled)
        sq=scaled.T@scaled
        err=err*(2*size+err)+gamma*size**2
        scaled=sq
        degree*=2
        better=bound*(induced(scaled)+err)**(1/degree)*(1+16*n*U)
        if step>=2 and better<9.35e-10:
            break
    return min(bound,better)


def coefficients(sec,center,radius):
    """H and D shifted by a common scalar, as constant and linear coefficients on [-1,1]."""
    shift=float(np.median(sec.d.diagonal()))
    h=(sec.h-shift*np.eye(len(sec.h)))+center*sec.slope
    d=(sec.d-shift*np.eye(len(sec.h)))+center*sec.ds
    h1=radius*sec.slope
    d1=radius*sec.ds
    # Recover the small difference directly, before the scalar shift and field addition.
    v=(sec.h-sec.d)+center*(sec.slope-sec.ds)
    v1=radius*(sec.slope-sec.ds)
    return (h,d,v),(h1,d1,v1)


def inspect_interval(sec,lo,hi,qs):
    """Interpolate Q-I linearly or quadratically. Bound the residual at every parameter."""
    from math import comb
    n=len(sec.h)
    ident=np.eye(n)
    ls=[q-ident for q in qs]
    if len(qs)==3:
        # Convert L(-1), L(0), L(1) to Bernstein controls on [0,1].
        ls[1]=2*ls[1]-.5*(ls[0]+ls[-1])
    mid=(lo+hi)*.5
    radius=(hi-lo)*.5
    base,lin=coefficients(sec,mid,radius)
    degree=len(ls)-1
    def action(co,l,weight):
        h,d,v=co
        return weight*v+h@l-l@d
    # Product of a degree-1 operator and a degree-k witness, in Bernstein form.
    # Form the base commutator only once per coefficient, and combine opposite field terms first.
    caps=[]
    for j in range(degree+2):
        right=j/(degree+1)
        left=1-right
        l=ls[min(j,degree)]
        r=ls[max(j-1,0)]
        common=left*l+right*r
        slope=right*r-left*l
        res=action(base,common,1.)+action(lin,slope,right-left)
        caps.append(tight(res))
    # For the small dot-product and coefficient arithmetic errors, dominate every
    # |H||L| and |L||D| using products of induced norms of the entrywise absolute matrices.
    lim=max(induced(l) for l in ls)
    width=max(abs(lo),abs(hi))
    scale=induced(sec.h)+induced(sec.d)+width*(induced(sec.slope)+induced(sec.ds))
    hscale=sum(induced(m) for co in (base,lin) for m in co[:2])
    gamma=(n+10)*U/(1-(n+10)*U)
    rounding=gamma*hscale*lim+100*U*scale*(1+lim)
    orth=induced(qs[0].T@qs[0]-ident)+gamma*induced(qs[0])**2
    excursion=max(induced(l-ls[0]) for l in ls)
    floor=np.sqrt(max(0,1-orth))-excursion-32*U*(1+lim)
    bound=(max(caps)+rounding)/floor if floor>0 else float('inf')
    return dict(bound=float(bound)*(1+32*U),sigmaLower=float(floor),residual=max(caps),
                rounding=float(rounding))
