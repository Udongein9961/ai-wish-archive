"""A circle certificate from up to five weighted entries of the two-body commutator."""
from fractions import Fraction as F
from itertools import combinations
from cluster import (GRID,ROWS,COLS,constant,geometry,lower_from_model,np,ratio,transformed)
from scipy.linalg import qr


def witness(h,pair,minus):
    angles=2*np.pi*np.arange(5)/5
    m=np.asarray(h/GRID,float)
    signals=[]
    for a in angles:
        s=np.eye(6);s[list(minus),list(minus)]=-1
        co,si=np.cos(a),np.sin(a)
        s[np.ix_(pair,pair)]=[[co,si],[si,-co]]
        product=m@np.kron(s,s)
        signals.append((product-product.T)[ROWS,COLS])
    f=np.array([np.ones(5),2*np.cos(angles),2*np.sin(angles),
                2*np.cos(2*angles),2*np.sin(2*angles)])@signals/5
    _,_,piv=qr(f[1:],mode='economic',pivoting=True)
    ids=piv[:4]
    coeff=-np.linalg.lstsq(f[1:,ids],f[1:],rcond=1e-12)[0]
    residual=f+f[:,ids]@coeff
    scored=(abs(residual[0])-abs(residual[1:]).sum(0))/(1+abs(coeff).sum(0))
    single=abs(f[0])-abs(f[1:]).sum(0)
    w=np.zeros(len(ROWS))
    if np.max(single)>=np.max(scored):
        w[int(np.argmax(single))]=1
    else:
        k=int(np.argmax(scored));w[ids]=coeff[:,k];w[k]+=1
    if max(abs(w))<1e-12:
        w[:]=0;w[int(np.argmax(single))]=1
    weights=np.rint(w*(1<<42)/max(abs(w))).astype(np.int64)
    return [[int(ROWS[k]),int(COLS[k]),int(weights[k])] for k in np.flatnonzero(weights)]


def evaluated(h,pair,minus,weights,x,y,d):
    def orbital(k):
        if k==pair[0]: return ((pair[0],x),(pair[1],y))
        if k==pair[1]: return ((pair[0],y),(pair[1],-x))
        return ((k,-d if k in minus else d),)
    def entry(i,j):
        return sum(h[i,6*a+b]*v*w for a,v in orbital(j//6) for b,w in orbital(j%6))
    return F(sum(t*(entry(i,j)-entry(j,i)) for i,j,t in weights),d*d)


def circle_bound(h,pair,minus,weights):
    east,west,north,south,diagonal=[evaluated(h,pair,minus,weights,x,y,d) for x,y,d in
                          [(1,0,1),(-1,0,1),(0,1,1),(0,-1,1),(3,4,5)]]
    a=(east+west+north+south)/4
    b=(east-west)/2;c=(north-south)/2;d=(east+west-north-south)/4
    e=(25*(diagonal-a)-15*b-20*c+7*d)/24
    return max(F(0),(abs(a)-abs(b)-abs(c)-abs(d)-abs(e))/(2*GRID*sum(abs(t) for _,_,t in weights)))


def compact_certificate(exact,ranks=(1,2,3)):
    h,eta,w=transformed(exact)
    pair,rho,inverse,norm=geometry(h)
    rest=sorted(set(range(6))-set(pair))
    out=dict(frame=w.tolist(),cluster=list(pair),basisError=float(eta),ranks={},method='weighted')
    for rank in ranks:
        bounds=[];witnesses=[]
        for inside in range(len(pair)+1):
            if not 0<=rank-inside<=len(rest): continue
            for mask in combinations(rest,rank-inside):
                if inside==1:
                    weights=witness(h,pair,mask)
                    witnesses.append(dict(mask=list(mask),weights=weights))
                    bounds.append(circle_bound(h,pair,mask,weights))
                else: bounds.append(constant(h,mask+pair if inside else mask))
        base=min(bounds)
        lo=max(F(0),lower_from_model(base,rho,inverse,norm)-eta)
        result=F((lo.numerator<<60)//lo.denominator,1<<60)
        out['ranks'][str(rank)]=dict(lower=ratio(result),value=float(result),reduced=float(base),
                                     fixed=len(bounds)-len(witnesses),witnesses=witnesses)
    return out
