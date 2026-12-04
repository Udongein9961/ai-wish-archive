"""A rational lower bound covering every spatial reflection normal, including tilted axes."""
from axes import np, ALPHA, orthogonal_rational, lift, commutator, Fraction


def tangent_separator(h,q,i):
    # A three-entry functional annihilates the two tangential first derivatives.
    e=q[:,i]
    s=np.eye(4,dtype=object)
    s[:3,:3]=np.eye(3,dtype=int)-2*np.outer(e,e);s[3,3]=-1
    value=commutator(h,np.kron(s,s)).ravel()
    derivatives=[]
    for j in range(3):
        if j==i: continue
        t=q[:,j]
        d=np.zeros((4,4),dtype=object);d[:3,:3]=-2*(np.outer(e,t)+np.outer(t,e))
        deriv=np.kron(s,d)+np.kron(d,s)
        derivatives.append(commutator(h,deriv).ravel())
    x,y=derivatives
    # Choose two stable pivot rows numerically, form all witnesses in exact arithmetic.
    xf,yf=np.asarray(x,float),np.asarray(y,float)
    p,r=np.unravel_index(np.argmax(abs(np.outer(xf,yf)-np.outer(yf,xf))),(len(x),len(x)))
    det=x[p]*y[r]-x[r]*y[p]
    if not det: return Fraction(0)
    l1=x[r]*y-y[r]*x
    l2=y[p]*x-x[p]*y
    norm=abs(l1)+abs(l2)+abs(det)
    projected=l1*value[p]+l2*value[r]+det*value
    return max(abs(projected)/norm)


def lower_bound(h):
    a=h[np.ix_(ALPHA,ALPHA)]
    _,v=np.linalg.eigh(np.asarray(a-a[0,0]*np.eye(3,dtype=int),float))
    q=orthogonal_rational(v);diag=q.T@a@q
    ds=np.diag(diag);rho=max(abs(diag-np.diag(ds)).sum(1))
    gaps=[min(abs(ds[i]-ds[j]) for j in range(3) if j!=i) for i in range(3)]
    hc=h-h[0,0]*np.eye(16,dtype=int);cap=max(abs(hc).sum(1))
    vals=[max(abs(commutator(hc,lift(np.eye(3,dtype=int)-2*np.outer(e,e),-1))).ravel())/2 for e in q.T]
    tangent=[tangent_separator(hc,q,i) for i in range(3)]
    def excluded(tol):
        d=tol+rho
        for gap,base,sep in zip(gaps,vals,tangent):
            if gap<=d: return False
            angle=d/(gap-d)
            if base>tol+4*cap*angle: continue
            if angle<=Fraction(1,2) and sep>2*tol+32*cap*angle**2: continue
            return False
        return True
    lo=Fraction(0);hi=Fraction(1)
    for _ in range(58):
        mid=(lo+hi)/2
        if excluded(mid): lo=mid
        else: hi=mid
    return lo
