"""Gap reuse and endpoint certificates for the frozen 64-leaf H8 response model."""
from bisect import bisect_left, insort
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import numpy as np
from projector_fences import LocalProof, eigen_enclosure
from projector_fast_audit import Ball
from projector_response import CLUSTERS, SPAN, Direct, Frames, graph_model, root_anchor

LIMIT=F(1,10**6)
PAD=F(1,2**45)


def mesh(l,r,depth):
    if not depth:
        yield l,r
    else:
        m=(l+r)*.5
        yield from mesh(l,m,depth-1)
        yield from mesh(m,r,depth-1)


class Spectra:
    """Cache ordered boundary energies of H(t)-shift*t*I, using exact coordinates."""
    def __init__(self):
        self.times=[]
        self.data={}

    def save(self,t,d,err,offset):
        if t not in self.data:
            insort(self.times,t)
            self.data[t]=([F(d[i])-offset for i in (0,1,5)],err)

    def nearest(self,t):
        i=bisect_left(self.times,t)
        return min(self.times[max(0,i-1):i+1],key=lambda s:abs(t-s))


def local_targets(proof,z,eta):
    rho=abs(F(z))+eta
    targets=[]
    for bs,res,gram,ys,bslope in proof.groups:
        at=bs[-1]
        for b in reversed(bs[:-1]):
            at=b.plus(at.times(z))
        sym=Ball((at.x+at.x.T)*.5)
        mu,err=eigen_enclosure(sym)
        err+=at.plus(sym,-1).upper()+eta*sum(i*rho**(i-1)*n for i,n in enumerate(bslope,1))
        floor=1-gram-sum(rho**i*n for i,n in enumerate(ys,1))
        if floor<=0:
            return None
        targets.append((mu[0]-err,mu[-1]+err,sum(rho**i*n for i,n in enumerate(res))/floor))
    return targets


def tree_certificate(proof,a,cache,cnt,reuse):
    mid,width,shift=map(F,(a['mid'],a['width'],a['shift']))
    if reuse:
        u=Ball(a['u'])
        floor=1-u.T().mul(u).plus(Ball(np.eye(len(a['d']))),-1).upper()
        assert floor>0
        error=proof.h.mul(u).plus(u.mul(Ball(np.diag(a['d']))),-1).upper()/floor
        cache.save(mid,a['d'],error,mid*shift)
    cells=[]
    def visit(l,r,depth):
        z=(l+r)*.5
        t=mid+F(z)*width
        eta=F((r-l)*.5)+PAD
        target=local_targets(proof,z,eta)
        def check(point,outer,e):
            low,second,sixth=outer
            gap_a=second-target[0][1]-e
            gap_b=min(target[1][0]-low,sixth-target[1][1])-e
            if min(gap_a,gap_b)<=0:
                return False
            cap=2*target[0][2]/gap_a+target[1][2]/gap_b
            if cap>=LIMIT:
                return False
            cells.append(dict(l=l,r=r,anchor=str(point),bound=str(cap)))
            return True
        if target is not None:
            if reuse:
                anchor=cache.nearest(t)
                energies,err=cache.data[anchor]
                drift=(eta+abs(t-anchor)/width)*proof.slope
                if check(anchor,[x+mid*shift for x in energies],err+drift):
                    cnt['cachedPass']+=1
                    return True
            if not reuse or t!=anchor:
                cnt['freshFull']+=1
                d,err=eigen_enclosure(proof.h.plus(proof.v.times(z)))
                if reuse:
                    cache.save(t,d,err,mid*shift)
                if check(t,[d[i] for i in (0,1,5)],err+eta*proof.slope):
                    return True
        return depth<4 and visit(l,z,depth+1) and visit(z,r,depth+1)
    return cells if visit(-1.,1.,0) else None


def positive(matrix):
    # Certify M = LL^T + pI + E, with ||E||_2 < p.
    p=2.**-26
    padded=matrix.plus(Ball(p*np.eye(len(matrix.x))),-1)
    try:
        factor=Ball(np.linalg.cholesky(padded.x))
    except np.linalg.LinAlgError:
        return False
    return padded.plus(factor.mul(factor.T()),-1).upper()<F(p)


def endpoint_certificate(proof,a,radius,cnt):
    # Bounds on B use the affine symmetric part D + z*A and a uniform remainder.
    u=Ball(a['u'])
    g=u.T().mul(u)
    h=u.T().mul(proof.h).mul(u)
    v=u.T().mul(proof.v).mul(u)
    tests=[]
    caps=[]
    for sl,(bs,res,gram,ys,bslope),budget in zip(CLUSTERS,proof.groups,
                                                  [LIMIT/4,LIMIT*49/100],strict=True):
        floor=1-gram-sum(radius**i*n for i,n in enumerate(ys,1))
        if floor<=0:
            return None
        need=sum(radius**i*n for i,n in enumerate(res))/(floor*budget)
        tail=sum(radius**i*n for i,n in enumerate(bslope,1) if i>=2)
        for z in (-float(radius),float(radius)):
            line=bs[0].plus(bs[1].times(z))
            sym=Ball((line.x+line.x.T)*.5)
            d,e=eigen_enclosure(sym)
            margin=e+line.plus(sym,-1).upper()+tail+need
            # H - boundary*I strictly positive on U[:,sl.stop:] is sufficient
            # by min-max. Reverse the sign on U[:,:sl.start] for the lower edge.
            for start,stop,sign,cut in [(sl.stop,len(a['d']),1,d[-1]+margin)]+(
                    [(0,sl.start,-1,d[0]-margin)] if sl.start else []):
                q=float(cut)
                q=np.nextafter(q,np.inf if sign==1 else -np.inf)
                assert sign*(F(q)-cut)>=0
                sub=np.s_[start:stop,start:stop]
                def block(m):
                    return Ball(m.x[sub],m.r)
                m=block(h).plus(block(v).times(z)).plus(block(g).times(q),-1).times(sign)
                cnt['endpointTests']+=1
                if not positive(m):
                    return None
                tests.append([z,start,stop,sign,q])
        caps.append(budget)
    return dict(bounds=list(map(str,[*caps,2*caps[0]+caps[1]])),tests=tests)


class Frozen(Frames):
    def __init__(self,h,v,o,mode):
        Direct.__init__(self,h,v,o)
        self.ends,self.rows,self.proofs=[],[],[]
        self.count=Counter()
        self.digest=sha256()
        cache=Spectra()
        for lo,hi in mesh(-SPAN,SPAN,6):
            mid,width=(lo+hi)*.5,(hi-lo)*.5
            a=root_anchor(h,v,mid,width)
            self.count['modelFull']+=1
            s=a['u'].T@(a['step']@a['u'])
            models=[graph_model(a['d'],a['u'],s,sl,4) for sl in CLUSTERS]
            for y,b in models:
                for m in [*y,*b]:
                    self.digest.update(m.tobytes())
            rad=max(abs(F(t)-F(mid))/F(width) for t in (lo,hi))
            assert rad<=1+PAD
            proof=LocalProof(a,models)
            if mode=='endpoint':
                cert=endpoint_certificate(proof,a,1+PAD,self.count)
            else:
                cert=tree_certificate(proof,a,cache,self.count,mode=='reuse')
            self.ends.append(hi)
            self.proofs.append(cert)
            self.rows.append((a,models,lo,hi) if cert is not None else None)

