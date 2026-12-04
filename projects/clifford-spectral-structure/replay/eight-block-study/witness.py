"""Approximate intertwiner for intact point-group blocks using near-resonant eigenspaces."""
from model import np
from scipy.linalg import block_diag
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


def crossing_pairs(sec,width):
    ends=[np.concatenate([np.linalg.eigvalsh(a+t*b) for a,b in sec.parts]) for t in (-width,width)]
    left,right=[e[:,None]-e for e in ends]
    tag=sec.labels[:,None]^sec.labels
    return (left*right<=0)&(tag>1)


def make(sec,t,gap=1e-6,soft=0.,amplitude=1e-13,leave=None):
    local=[np.linalg.eigh(a+t*b) for a,b in sec.parts]
    e=np.concatenate([x for x,u in local])
    u=block_diag(*(u for x,u in local))
    leak=(sec.h-sec.d)+t*(sec.slope-sec.ds)
    v=u.T@leak@u
    v=(v+v.T)*.5
    sep=e[None,:]-e[:,None]
    far=abs(sep)>gap
    if soft:
        partner=(sec.labels[:,None]^sec.labels)==1
        near=(~far)&partner&(abs(v)>amplitude)
        s=np.where(near,0.,v*sep/(sep**2+soft**2))
    else:
        s=np.divide(v,sep,out=np.zeros_like(v),where=far)
        near=(~far)&(abs(v)>amplitude)
    if leave is not None:
        s[leave]=0.
    np.fill_diagonal(near,False)
    count,labels=connected_components(csr_matrix(near),directed=False)
    sizes=np.bincount(labels)
    rot=np.eye(len(e))
    largest_shift=0.
    for k in np.flatnonzero(sizes>1):
        ix=np.flatnonzero(labels==k)
        ix=ix[np.argsort(e[ix],kind='stable')]
        center=e[ix].mean()
        old=e[ix]-center
        shifts,w=np.linalg.eigh(np.diag(old)+v[np.ix_(ix,ix)])
        w*=np.where(np.diag(w)<0,-1.,1.)
        rot[np.ix_(ix,ix)]=w
        largest_shift=max(largest_shift,float(abs(shifts-old).max()))
    q=u@((np.eye(len(e))+s+.5*(s@s))@rot)@u.T
    return q,dict(groups=sizes[sizes>1].tolist(),maxShift=largest_shift)
