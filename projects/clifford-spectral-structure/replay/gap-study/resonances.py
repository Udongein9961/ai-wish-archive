"""Keep resonant pairs together; certify a proposed small-cluster Hamiltonian by its residual."""
import json
from time import perf_counter_ns
from certificate import BUDGET,UROUND,norms
from operators import HERE,blocks,case,matrix,np,propose
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.linalg import block_diag


def residual_cap(h,q,k):
    n=len(h)
    # Subtract a common scalar only to reduce the residual-evaluation error.
    center=h.diagonal().mean()
    ident=np.eye(n)
    a=h-center*ident
    b=k-center*ident
    ax,bx,qx=abs(a),abs(b),abs(q)
    gamma=(n+6)*UROUND/(1-(n+6)*UROUND)
    # Absolute product estimates are positive; inflate for their own accumulation.
    orth=norms(q.T@q-ident)[0]+gamma*(norms(qx.T@qx)[0]+1)/(1-gamma)
    residual=norms(a@q-q@b)[0]+gamma*norms(ax@qx+qx@bx)[0]/(1-gamma)
    if orth>=1:
        return float('inf')
    polar=orth/(1+np.sqrt(1-orth))
    round_shift=8*UROUND*(abs(h.diagonal()).max()+abs(k.diagonal()).max()+abs(center))
    return float((residual+(norms(a)[0]+norms(b)[0])*polar+round_shift)*(1+16*UROUND))


def solve(a,c,b,delta=1e-6):
    wa,ua=np.linalg.eigh(a)
    wc,uc=np.linalg.eigh(c)
    gaps=wc[None,:]-wa[:,None]
    v=ua.T@b@uc
    far=abs(gaps)>delta
    x=np.divide(v,gaps,out=np.zeros_like(v),where=far)
    keep=(~far)&(abs(v)>1e-13)
    dims=len(a),len(c)
    n=sum(dims)
    k=np.diag(np.r_[wa,wc])
    k[:len(a),len(a):]=v*keep
    k[len(a):,:len(a)]=(v*keep).T
    s=np.zeros((n,n))
    s[:len(a),len(a):]=x
    s[len(a):,:len(a)]=-x.T
    q=block_diag(ua,uc)@(np.eye(n)+s+.5*(s@s))
    bound=residual_cap(np.block([[a,b],[b.T,c]]),q,k)
    count,labels=connected_components(csr_matrix(k),directed=False)
    sizes=np.bincount(labels)
    vals=k.diagonal()[sizes[labels]==1].tolist()
    for j in np.flatnonzero(sizes>1):
        ix=np.flatnonzero(labels==j)
        vals.extend(np.linalg.eigvalsh(k[np.ix_(ix,ix)]))
    return np.sort(vals),dict(bound=bound,nearEdges=int(keep.sum()),components=int(count),
                              maxSize=int(sizes.max()),nontrivial=sizes[sizes>1].tolist())


if __name__=='__main__':
    # The previous smallest-coupling N2 candidate fails the bare Sylvester test.
    p=case('N2')
    h,g,_,ix,_=propose(p,'replay')
    a,c,b=blocks(matrix(p,h,g),ix)
    times=[]
    for _ in range(7):
        start=perf_counter_ns()
        vals,report=solve(a,c,b)
        times.append((perf_counter_ns()-start)*1e-6)
    error=float(max(abs(vals+p['e']-p['ref'])))
    assert error<BUDGET and error<=report['bound']
    toy_vals,toy=solve(np.zeros((1,1)),np.zeros((1,1)),np.array([[2e-8]]))
    assert toy['maxSize']==2 and max(abs(toy_vals-[-2e-8,2e-8]))<1e-16
    (HERE/'resonances.json').write_text(json.dumps(dict(**report,error=error,msFromMatrix=times,
                                                       resonantControl=toy),indent=2)+'\n')
    print(report['bound'],report['components'],report['maxSize'],error)
