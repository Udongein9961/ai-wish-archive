"""Infer a rank-two odd orbital plane using only a real (1 alpha, 1 beta) Hamiltonian."""
from itertools import combinations
import numpy as np
from coupled import recover

DIM=6
IDENTITY=np.eye(DIM)
PAIRS=list(combinations(range(DIM),2))
BUDGET=1.e-10


def sector_indices(pair):
    negative=np.zeros(DIM,dtype=bool)
    negative[list(pair)]=True
    odd=(negative[:,None]^negative).ravel()
    return np.flatnonzero(~odd),np.flatnonzero(odd)


SECTORS=[sector_indices(p) for p in PAIRS]


def change_basis(h,basis):
    u=np.kron(basis,basis)
    return u.T@h@u


def covariants(h):
    tensor=h.reshape(6,6,6,6)
    first=np.einsum('ibjb->ij',tensor)
    second=np.einsum('ibjb->ij',(h@h).reshape(6,6,6,6))
    return first,second


def estimates(h):
    first,second=covariants(h)
    for name,a in [('partial',first),('quadratic',second),('combined',first+second)]:
        values,basis=np.linalg.eigh((a+a.T)/2)
        yield name,basis


def in_basis(h,basis):
    rotated=change_basis(h,basis)
    scores=[float(np.linalg.norm(rotated[np.ix_(pos,neg)],'fro')) for pos,neg in SECTORS]
    return scores


def spectral_leak(h,v):
    p=v@v.T
    s=IDENTITY-2*p
    r=np.kron(s,s)
    product=h@r
    return float(np.linalg.norm(product-product.T,2)/2)


def initial(h):
    proposals=[]
    for name,basis in estimates(h):
        for pair,score in zip(PAIRS,in_basis(h,basis),strict=True):
            proposals.append((score,name,basis[:,pair]))
    return sorted(proposals,key=lambda r:r[0])


def doublets(eigenvalues):
    gaps=np.diff(eigenvalues)
    breaks=np.flatnonzero(gaps>1e-6*max(1.,np.ptp(eigenvalues)))+1
    return [list(map(int,group)) for group in np.split(np.arange(6),breaks) if len(group)==2]


def centered(h):
    return h-np.eye(len(h))*h[0,0]


def generator(basis,pairs,sign):
    gen=np.zeros((6,6))
    for (a,b),mult in zip(pairs,(1,sign),strict=True):
        gen[b,a]=mult
        gen[a,b]=-mult
    return basis@gen@basis.T


def generator_residual(h,j):
    k=np.kron(j,IDENTITY)+np.kron(IDENTITY,j)
    return h@k-k@h


def coupled_planes(h):
    first,second=covariants(h)
    best=None
    for name,a in [('partial',first),('quadratic',second),('combined',first+second)]:
        vals,basis=np.linalg.eigh((a+a.T)/2)
        pairs=doublets(vals)
        if len(pairs)!=2: continue
        p,q=pairs
        base_h=change_basis(h,basis)
        generators=[generator(basis,pairs,sgn) for sgn in (1,-1)]
        j=min(generators,key=lambda g:np.linalg.norm(generator_residual(h,g),'fro'))
        for angle in (0.,np.pi/4,np.pi/8,-np.pi/8):
            rot=IDENTITY.copy()
            c,s=np.cos(angle),np.sin(angle)
            rot[np.ix_(p,p)]=[[c,-s],[s,c]]
            trial=change_basis(base_h,rot) if angle else base_h
            _,t=recover(trial,pairs)
            if not np.isfinite(t): continue
            c,s=np.cos(np.arctan(t)),np.sin(np.arctan(t))
            # recover() uses R=[cos(2x),sin(2x);sin(2x),-cos(2x)].
            v=np.column_stack(((basis@rot)[:,p[1]],-s*basis[:,q[0]]+c*basis[:,q[1]]))
            score=spectral_leak(h,v)
            result=dict(v=v,j=(j-j.T)/2,score=score,source=name,anchor=angle)
            if best is None or score<best['score']: best=result
            if score<.5*BUDGET: return best
    return best


def propose(h,rank=2):
    h=centered(h)
    if rank==2:
        family=coupled_planes(h)
        if family is not None and family['score']<=BUDGET:
            return family
        candidates=initial(h)
    else:
        candidates=[]
        masks=list(combinations(range(6),rank))
        if rank==3: masks=[mask for mask in masks if 0 in mask]
        sectors=[sector_indices(mask) for mask in masks]
        for name,basis in estimates(h):
            z=change_basis(h,basis)
            for mask,(pos,neg) in zip(masks,sectors,strict=True):
                score=float(np.linalg.norm(z[np.ix_(pos,neg)],'fro'))
                candidates.append((score,name,basis[:,mask]))
        candidates.sort(key=lambda item:item[0])
    best=None
    for fro,name,v in candidates:
        if best is not None and fro>np.sqrt(18)*best['score']: break
        score=spectral_leak(h,v)
        if best is None or score<best['score']:
            best=dict(score=score,v=v,source=name,j=None,anchor=None)
        if score<.5*BUDGET: break
    return best
