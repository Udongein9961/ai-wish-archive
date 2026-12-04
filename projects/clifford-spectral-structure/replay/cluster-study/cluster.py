"""Certified lower bounds for S tensor S, allowing a free line in a two-orbital cluster."""
import heapq
from fractions import Fraction
from itertools import combinations
from math import comb,lcm
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'plane-study'))
from data import np
from proof import integer_h
from planes import sector_indices

GRID=1<<62
FRAME=1<<48
EYE=np.eye(6,dtype=int)
ROWS,COLS=np.triu_indices(36,1)


def bernstein_transform():
    """Integer multiple of the inverse quartic Bernstein collocation matrix."""
    matrix=[]
    for k in range(5):
        u=Fraction(k,4)
        matrix.append([comb(4,j)*u**j*(1-u)**(4-j) for j in range(5)])
    a=np.column_stack([matrix,np.eye(5,dtype=int)])
    for i in range(5):
        p=next(j for j in range(i,5) if a[j,i])
        a[[i,p]]=a[[p,i]]
        a[i]=a[i]/a[i,i]
        for j in range(5):
            if j!=i: a[j]=a[j]-a[j,i]*a[i]
    inverse=a[:,5:]
    den=lcm(*(x.denominator for x in inverse.ravel()))
    return np.array(den*inverse,dtype=int)


BERN=bernstein_transform()


def transformed(exact,frame=None):
    raw,den=exact
    raw=raw-raw[0,0]*np.eye(36,dtype=object)
    a=np.trace(raw.reshape(6,6,6,6),axis1=1,axis2=3)
    if frame is None:
        _,q=np.linalg.eigh(np.asarray(a/den,float))
        frame=np.rint(q*FRAME).astype(np.int64)
    w=np.asarray(frame,dtype=object)
    defect=Fraction(max(abs(w.T@w-FRAME**2*np.eye(6,dtype=object)).sum(1)),FRAME**2)
    if defect>=1: raise ValueError('singular or inaccurate proposed coordinate frame')
    u=np.kron(w,w)
    divisor=den*FRAME**4
    scaled=(2*GRID*(u.T@raw@u)+divisor)//(2*divisor)
    assert np.array_equal(scaled.T,scaled)
    norm=Fraction(max(abs(raw).sum(1)),den)
    error=norm*defect*(2+defect)*(1+(1+defect)**2)+Fraction(36,2*GRID)
    return scaled,error,frame


def geometry(h):
    a=np.trace(h.reshape(6,6,6,6),axis1=1,axis2=3)
    ds=a.diagonal()
    gap,i,j=min((abs(ds[i]-ds[j]),i,j) for i,j in combinations(range(6),2))
    cluster=(i,j) if 1000*gap<GRID else ()
    rho=Fraction(max(abs(a-np.diag(ds)).sum(1)),GRID)
    sums=[]
    for i in range(6):
        far=[abs(ds[i]-ds[j]) for j in range(6) if i!=j and not(i in cluster and j in cluster)]
        if 0 in far: return cluster,rho,None,None
        sums.append(sum(Fraction(GRID,g) for g in far))
    radius=abs(h).sum(1)-abs(h.diagonal())
    norm=Fraction(max(h.diagonal()+radius)-min(h.diagonal()-radius),2*GRID)
    return cluster,rho,max(sums),norm


def constant(h,mask):
    even,odd=sector_indices(mask)
    return Fraction(max(abs(h[np.ix_(even,odd)]).ravel()),GRID)


def samples(h,pair,mask,hand):
    data=[]
    for k in range(-2,3):
        d=4+k*k
        s=d*EYE.copy()
        s[list(mask),list(mask)]=-d
        x=hand*(4-k*k);y=4*k
        s[np.ix_(pair,pair)]=[[x,y],[y,-x]]
        product=h@np.kron(s,s)
        data.append(np.r_[(product-product.T)[ROWS,COLS],d*d])
    return BERN@np.array(data,dtype=object)


def split(coeffs):
    layer=coeffs
    left=[];right=[]
    for j in range(5):
        left.append(layer[0]*(1<<(4-j)));right.append(layer[-1]*(1<<(4-j)))
        layer=layer[:-1]+layer[1:]
    return np.array(left),np.array(right[::-1])


def interval_bound(c):
    low=np.min(c[:,:-1],axis=0)
    high=np.max(c[:,:-1],axis=0)
    signed=np.maximum(low,-high)
    ix=int(np.argmax(signed))
    lower=Fraction(max(0,signed[ix]),2*GRID*max(c[:,-1]))
    upper=min(Fraction(max(abs(c[k,:-1])),2*GRID*c[k,-1]) for k in (0,-1))
    return lower,upper,ix


def circle(h,cluster,mask,hand,limit):
    coeffs=samples(h,cluster,mask,hand)
    heap=[]
    def put(c,path):
        low,endpoint,ix=interval_bound(c)
        heapq.heappush(heap,(low,path,ix,c))
        return endpoint
    endpoint=put(coeffs,'')
    while len(heap)<limit and 5*heap[0][0]<4*endpoint and endpoint>Fraction(1,10**14):
        _,path,_,c=heapq.heappop(heap)
        left,right=split(c)
        endpoint=min(endpoint,put(left,path+'0'),put(right,path+'1'))
    # Each leaf and matrix index specifies an independently checkable witness.
    leaves=[[p,int(ROWS[ix]),int(COLS[ix])] for _,p,ix,_ in sorted(heap,key=lambda item:item[1])]
    return heap[0][0],leaves


def lower_from_model(base,rho,inverse,norm):
    if inverse is None or base<=0: return Fraction(0)
    def excludes(e):
        t=(6*e+rho)*inverse
        return t<Fraction(1,2) and base>e+4*norm*(t+2*t*t)
    low=Fraction(0);high=base
    for _ in range(38):
        m=(low+high)/2
        if excludes(m): low=m
        else: high=m
    return low


def ratio(x):
    return [x.numerator,x.denominator]


def certificate(exact,ranks=(1,2,3),limit=64,frame=None):
    h,eta,w=transformed(exact,frame)
    pair,rho,inverse,norm=geometry(h)
    rest=[i for i in range(6) if i not in pair]
    record=dict(frame=w.tolist(),cluster=list(pair),basisError=float(eta),ranks={})
    for rank in ranks:
        bounds=[];charts=[]
        for n_inside in range(len(pair)+1):
            k=rank-n_inside
            if not 0<=k<=len(rest): continue
            for mask in combinations(rest,k):
                if n_inside==1:
                    for hand in (-1,1):
                        lower,leaves=circle(h,pair,mask,hand,limit)
                        charts.append(dict(mask=list(mask),hand=hand,leaves=leaves))
                        bounds.append(lower)
                else:
                    bounds.append(constant(h,mask+pair if n_inside else mask))
        reduced=min(bounds)
        lower=max(Fraction(0),lower_from_model(reduced,rho,inverse,norm)-eta)
        # Round the stated lower bound down to a short exact binary fraction.
        reported=Fraction((lower.numerator<<60)//lower.denominator,1<<60)
        record['ranks'][str(rank)]=dict(lower=ratio(reported),value=float(reported),reduced=float(reduced),
                                       fixed=len(bounds)-len(charts),charts=charts)
    return record
