"""A posteriori ordered-spectrum bounds for real symmetric two-block matrices."""
from operators import np

UROUND = np.finfo(float).eps / 2
BUDGET = 1e-9


def norms(mat):
    """Upper bounds on spectral and Frobenius norms of the stored binary64 matrix."""
    n = max(mat.shape)
    # Generous allowance for positive sums, products, square roots and divisions.
    inflate = 1 + 16 * n * UROUND
    fro = float(np.linalg.norm(mat)) * inflate
    induced = np.sqrt(abs(mat).sum(axis=0).max() * abs(mat).sum(axis=1).max()) * inflate
    return min(fro, float(induced)), fro


def residual(a,c,b,x):
    """Bound ||B-XC+AX||, including error in the two binary64 matrix products."""
    r = (b - x @ c) + a @ x
    xop, xf = norms(x)
    bop, bf = norms(b)
    n = max(b.shape)
    # ||fl(YZ)-YZ||_F <= gamma_n ||Y||_F ||Z||_F. Two further additions.
    gamma = (n+4)*UROUND/(1-(n+4)*UROUND)
    envelope = gamma * (bf + xf*(norms(a)[1]+norms(c)[1]))
    rcap = (norms(r)[0]+envelope)*(1+16*UROUND)
    return rcap, xop, bop


def witness(a,c,b,delta=1e-6):
    wa,ua = np.linalg.eigh(a)
    wc,uc = np.linalg.eigh(c)
    gaps = wc[None,:]-wa[:,None]
    coupling = (ua.T@b)@uc
    far = abs(gaps)>delta
    coeff = np.divide(coupling,gaps,out=np.zeros_like(coupling),where=far)
    x = (ua@coeff)@uc.T
    return x,np.sort(np.r_[wa,wc]),dict(
        closestGap=float(abs(gaps).min()), nearPairs=int((~far).sum()),
        nearCouplingF=float(np.linalg.norm(coupling[~far])), couplingF=float(np.linalg.norm(coupling)),
        split=[len(wa),len(wc)])


def cap(a,c,b,x):
    r,s,v = residual(a,c,b,x)
    # [S,D] differs from V by at most r, so ||[S,D]|| <= v+r.
    return (r+s*(v+r))*(1+16*UROUND)


def corrected(a,c,b,x):
    """Block diagonal second-order Hamiltonian and unitary-conjugation remainder."""
    r,s,v = residual(a,c,b,x)
    y = x@b.T
    z = x.T@b
    aa = a-(y+y.T)*.5
    cc = c+(z+z.T)*.5
    n=max(b.shape)
    gamma=(n+4)*UROUND/(1-(n+4)*UROUND)
    rounding=8*UROUND*(norms(a)[1]+norms(c)[1])+4*gamma*norms(x)[1]*norms(b)[1]
    bound = r*(1+s)+s*s*((2/3)*(v+r)+2*v)+rounding
    return aa,cc,bound*(1+16*UROUND)


def interval(left,right,x0,x1):
    """Affine A,C,B,X over one interval. Bound the quadratic residual by Bernstein control points."""
    a0,c0,b0 = left
    a1,c1,b1 = right
    r0,s0,v0 = residual(a0,c0,b0,x0)
    r1,s1,v1 = residual(a1,c1,b1,x1)
    # The middle coefficient is (R(D0,X1,B0)+R(D1,X0,B1))/2.
    # Combine the two residual matrices before taking their norm to retain cancellation.
    y0 = (b0-x1@c0)+a0@x1
    y1 = (b1-x0@c1)+a1@x0
    n = max(b0.shape)
    gamma = (n+6)*UROUND/(1-(n+6)*UROUND)
    envelope = gamma * (norms(b0)[1]+norms(b1)[1]+norms(x1)[1]*(norms(a0)[1]+norms(c0)[1])+
                        norms(x0)[1]*(norms(a1)[1]+norms(c1)[1]))/2
    rm = norms((y0+y1)*.5)[0] + envelope
    r = max(r0,r1,rm)*(1+16*UROUND)
    return (r+max(s0,s1)*(max(v0,v1)+r))*(1+16*UROUND)
