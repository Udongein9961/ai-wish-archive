"""Certified single-duration reference measurements for the two-leaf Ising ring."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, comb, floor, lcm

from leakage_box import HT, SIX, T, factor, field_cells, raw_node
from quartic_leakage import SINGLE
from residual_arc import ALPHA, UNIT
from temporal_design import BOUND, variance_cap
import numpy as np


ATT=(ALPHA,SINGLE,SINGLE)  # joint, short leaf, long leaf


@lru_cache(None)
def tiles(delta,tick,degree=11):
    """Integer Bernstein control nets for all three attenuated means of each flux hypothesis."""
    step=F(1,8)
    cells,indices,leb=field_cells(delta,step,degree)
    n=max(indices)+1
    values=np.zeros((2,3,n,n),dtype=object)
    err=0
    for i in indices:
        for j in indices:
            if j>i:
                continue
            traces,r,*_=raw_node(i*step,j*step,'both',False)
            values[:,:,i,j]=values[:,:,j,i]=traces[:,tick]
            err=max(err,r)
    pad=(1+leb)*factor(degree,2*tick*HT*step)+leb**2*err
    radii=np.array([ceil(UNIT*a*pad)+1 for a in ATT],dtype=np.int64)
    blocks=[]
    for i,(x,w,d) in enumerate(cells):
        for y,v,b in cells[:i+1]:
            grid=values[:,:,np.asarray(x)[:,None],y]
            coeff=w@grid@v.T
            for k,a in enumerate(ATT):
                den=d*b*a.denominator
                coeff[:,k]=(coeff[:,k]*a.numerator+den//2)//den
            blocks.append(coeff.astype(np.int64))
    return np.stack(blocks),radii


def linear(delta,tick,w,ref):
    """Score J+w*R, with arbitrary independent moment biases bounded by B."""
    blocks,rad=tiles(delta,tick)
    q,p=w.denominator,w.numerator
    assert (q+abs(p))*int(abs(blocks).max())<2**62
    s=q*blocks[:,:,0]+p*blocks[:,:,ref]
    pad=q*int(rad[0])+abs(p)*int(rad[ref])
    lo=floor(F(int(s[:,0].min())-pad,q))
    hi=ceil(F(int(s[:,1].max())+pad,q))
    threshold=round(F(lo+hi,2))
    raw=F(min(lo-threshold,threshold-hi),UNIT)
    m=raw/(1+abs(w))-BOUND
    return dict(time=str(tick*HT),weight=str(w),reference=ref,thresholdPico=threshold,
                normalizedGapLowerPico=floor(2*raw*UNIT/(1+abs(w))),shots=ceil(6/m**2) if m>0 else None)


def tune_short(delta,tick):
    """Maximize the coefficient-net lower bound on the dyadic grid of normalized weights."""
    blocks,rad=tiles(delta,tick)
    q=65536
    assert q*int(abs(blocks).max())<2**62
    def gap(k):
        # A minimum of linear functions minus a maximum is concave in k.
        s=(q-k)*blocks[:,:,0]-k*blocks[:,:,1]
        return int(s[:,0].min())-int(s[:,1].max())-2*((q-k)*int(rad[0])+k*int(rad[1]))
    lo,hi=0,q-1
    while lo<hi:
        k=(lo+hi)//2
        if gap(k)<gap(k+1):
            lo=k+1
        else:
            hi=k
    assert all(gap(lo)>=gap(j) for j in [max(0,lo-1),min(q-1,lo+1)])
    return F(-lo,q-lo)


def two_duration(delta,early,w,z):
    """Late J+wA, early zA. Both batches have independent offsets at each moment and duration."""
    last,rad=tiles(delta,int(T/HT))
    first,other=tiles(delta,early)
    den=lcm(w.denominator,z.denominator)
    p,r=int(w*den),int(z*den)
    norm=den+abs(p)+abs(r)
    assert norm*max(int(abs(last).max()),int(abs(first).max()))<2**62
    coeff=den*last[:,:,0]+p*last[:,:,1]+r*first[:,:,1]
    pad=den*int(rad[0])+abs(p)*int(rad[1])+abs(r)*int(other[1])
    lower=F(int(coeff[:,0].min())-pad,norm)
    upper=F(int(coeff[:,1].max())+pad,norm)
    cut=round((lower+upper)/2)
    gap=min(lower-cut,cut-upper)
    margin=gap/UNIT-BOUND
    row=dict(early=str(HT*early),late=str(T),lateWeight=str(w),earlyWeight=str(z),
             thresholdNormalizedPico=cut,normalizedGapLowerPico=floor(2*gap),shots=None)
    if margin<=0:
        return row
    count=ceil(6/margin**2)
    a=ceil(F(count*(den+abs(p)),norm))
    b=ceil(F(count*abs(r),norm))
    return dict(row,shots=a+b,lateShots=a,earlyShots=b)


def subboxes(delta,tick,levels=4,w=F(0)):
    blocks,rad=tiles(delta,tick)
    # Use the affine score as the vertical coordinate to reduce the variation inside a field cell.
    q,p=w.denominator,w.numerator
    norm=q+abs(p)
    assert norm*int(abs(blocks).max())<2**62
    score=(q*blocks[:,:,0]+p*blocks[:,:,1]+norm//2)//norm
    blocks=np.stack((score,blocks[:,:,1]),axis=2)
    rad=np.array([ceil(F(q*int(rad[0])+abs(p)*int(rad[1]),norm))+1,rad[1]])
    degree=blocks.shape[-1]-1
    div=2**degree
    left=np.array([[comb(i,j)*2**(degree-i) if j<=i else 0 for j in range(degree+1)]
                   for i in range(degree+1)],dtype=np.int64)
    right=left[::-1,::-1].copy()
    assert div*(int(abs(blocks).max())+levels+1)<2**62
    out=[]
    for block in blocks:
        sub=block[None]  # normalized score and the short leaf
        for _ in range(levels):
            sub=np.concatenate([(w@sub+div//2)//div for w in (left,right)])
            sub=np.concatenate([(sub@w.T+div//2)//div for w in (left,right)])
        # Two convex combinations per level, each rounded within half a trillionth.
        pad=rad[:2]+levels
        out.append(np.stack((sub.min(axis=(-2,-1))-pad,sub.max(axis=(-2,-1))+pad),axis=-1))
    return np.concatenate(out)


def lookup(rects,ref_buffer,width):
    """Threshold by observed short-leaf mean. Every intersecting calibration cell is included."""
    b=UNIT//200
    buffer=b+ref_buffer
    first=int((rects[:,:,1,0].min()-buffer)//width)
    last=int((rects[:,:,1,1].max()+buffer)//width)
    size=1<<(last-first).bit_length()
    def envelope(h,end,update,initial):
        # Insert each inclusive range into a binary interval tree. All bins then inherit
        # the most conservative bound from their ancestors. Equivalent to direct slice updates.
        tree=np.full(2*size,initial,dtype=np.int64)
        i=(rects[:,h,1,0]-buffer)//width-first+size
        k=(rects[:,h,1,1]+buffer)//width-first+size+1
        v=rects[:,h,0,end]
        while np.any(i<k):
            left=(i<k)&((i%2)==1)
            right=(i<k)&((k%2)==1)
            update.at(tree,i[left],v[left])
            update.at(tree,k[right]-1,v[right])
            i=(i+1)//2
            k=k//2
        for depth in range(size.bit_length()-1):
            lo=1<<depth
            children=tree[2*lo:4*lo].reshape(-1,2)
            update(children,tree[lo:2*lo,None],out=children)
        return tree[size:size+last-first+1]
    plus=envelope(0,0,np.minimum,2*UNIT)
    minus=envelope(1,1,np.maximum,-2*UNIT)
    both=(plus<2*UNIT)&(minus>-2*UNIT)
    cut=(plus+minus)//2
    margin=int(np.minimum(plus[both]-cut[both],cut[both]-minus[both]).min())-b
    cut[plus==2*UNIT]=2*UNIT
    cut[minus==-2*UNIT]=-2*UNIT
    if ref_buffer>0 and margin>0:
        # Two-sided reference event and one-sided joint event, each at most 0.025.
        shots=max(ceil(F(88*UNIT**2,10*ref_buffer**2)),ceil(F(74*UNIT**2,10*margin**2)))
    else:
        shots=None
    return dict(firstBin=first,widthPico=width,refBufferPico=ref_buffer,scoreMarginPico=margin,
                shots=shots,thresholdsPico=cut.tolist())


def nonlinear(delta,tick,levels=4,w=F(-7,128)):
    rects=subboxes(delta,tick,levels,w)
    width=UNIT//10000
    # The reference buffer increases while the available joint margin decreases.
    # Balance the two tail bounds on a 10^-6 grid, checking both sides of the crossover.
    low,high=0,10000
    while high-low>1:
        mid=(low+high)//2
        r=lookup(rects,mid*10**6,width)
        if r['scoreMarginPico']>0 and 88*r['scoreMarginPico']**2>=74*(mid*10**6)**2:
            low=mid
        else:
            high=mid
    base=lookup(rects,0,width)
    opts=[lookup(rects,k*10**6,width) for k in (low,high) if k]
    valid=[row for row in opts if row['shots']]
    chosen=min(valid,key=lambda row:row['shots']) if valid else base
    return dict(time=str(tick*HT),weight=str(w),subdivisionsPerCell=2**levels,rectanglesPerClass=len(rects),
                noiselessSamplingMarginPico=base['scoreMarginPico'],classifier=chosen)


def active(delta,tick,mismatch,kind):
    """Independent batches for a known constant reference or a physically reversed final parity."""
    if not 0<=mismatch<=2*BOUND or kind not in ('conserved','reversed'):
        raise ValueError('invalid channel or mismatch')
    blocks,rad=tiles(delta,tick)
    lower=int(blocks[:,0,0].min())-int(rad[0])
    upper=int(blocks[:,1,0].max())+int(rad[0])
    # Conserved protocol subtracts the measured reference and adds its known mean ALPHA.
    cut=round(F(lower+upper,2))
    nominal=F(min(lower-cut,cut-upper),UNIT)
    margin=nominal-(mismatch if kind=='conserved' else mismatch/2)
    row=dict(kind=kind,time=str(tick*HT),mismatch=str(mismatch),nominalGapPico=lower-upper,
             thresholdPico=cut,postDriftGapPico=floor(2*UNIT*margin),shots=None)
    if margin<=0:
        return row
    if kind=='reversed':
        n=ceil(3/margin**2)
        return dict(row,shots=2*n,mainShots=n,referenceShots=n,bound='Hoeffding')
    n=ceil(12/margin**2)
    best=(2*n,n,n,'Hoeffding')
    var=max(variance_cap([int(blocks[:,h,0].min())-int(rad[0]),int(blocks[:,h,0].max())+int(rad[0])])
            for h in (0,1))
    vr=1-(ALPHA-BOUND)**2
    for i in range(1,64):
        f=F(i,64)
        N=ceil(6*(var/f+vr/(1-f)+2*margin/(3*min(f,1-f)))/margin**2)
        a,b=ceil(N*f),ceil(N*(1-f))
        best=min(best,(a+b,a,b,'Bernstein'))
    return dict(row,shots=best[0],mainShots=best[1],referenceShots=best[2],bound=best[3])
