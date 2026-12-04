"""Small orthogonal least-squares fits when near symmetries fail certification."""
from itertools import combinations
from common import np,rotate
from recovery import cost,frame


def tangent(x,i,j):
    # Derivative of rotating each orbital index by L_ij=1, L_ji=-1.
    z=np.zeros_like(x)
    for axis in range(x.ndim):
        y=np.moveaxis(x,axis,0)
        d=np.moveaxis(z,axis,0)
        d[i]-=y[j]
        d[j]+=y[i]
    return z


def fit(h,g,q,flip,code):
    m=len(h)
    cut=flip.any(axis=0)
    bad=cut[code]
    pairs=[(i,j) for i,j in combinations(range(m),2) if cut[(1<<i)^(1<<j)]]
    eye=np.eye(m)
    for _ in range(4):
        r=np.r_[h.ravel(),g.ravel()][bad]
        jac=np.column_stack([np.r_[tangent(h,i,j).ravel(),tangent(g,i,j).ravel()][bad] for i,j in pairs])
        delta=np.linalg.lstsq(jac,-r,rcond=1e-8)[0]
        if np.linalg.norm(delta)<1e-13:
            break
        l=np.zeros_like(h)
        for (i,j),v in zip(pairs,delta,strict=True):
            l[i,j]=v
        l-=l.T.copy()
        u=np.linalg.solve(eye-l/2,eye+l/2)
        h2,g2=rotate(h,g,u)
        if np.linalg.norm(np.r_[h2.ravel(),g2.ravel()][bad])>=np.linalg.norm(r):
            break
        h,g,q=h2,g2,q@u
    return h,g,q


def refined(solver,h,g):
    h,g,q=frame(h,g,True)
    best=solver.improve(h,g,q)
    if best[3]:
        return best
    t=solver.lookup
    mag=2*abs(np.r_[h.ravel(),g.ravel()])
    weights=np.bincount(t.code,weights=mag,minlength=t.code_count)
    scores=t.flip@weights
    near=np.flatnonzero(scores<.001*max(mag))
    if len(near):
        trials=[near]+[[j] for j in near] if len(near)>1 else [near]
        for trial in trials:
            result=solver.improve(*fit(h,g,q,t.flip[trial],t.code))
            if cost(result[3],solver.n)<cost(best[3],solver.n):
                best=result
            if len(best[3])>=len(near)+1:
                break
    return best
