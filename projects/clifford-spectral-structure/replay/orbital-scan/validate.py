"""Reference spectra, publisher energies, and exact dyadic leakage checks."""
from inputs import np
from chemistry import terms
from scan import BlockSpectrum
from scipy.sparse import coo_matrix


class SpinSector:
    def __init__(self,m,na,nb):
        n=2*m
        a_mask=sum(1<<i for i in range(1,n,2))
        states=np.array([i for i in range(1<<n) if (i&a_mask).bit_count()==na and (i&~a_mask).bit_count()==nb])
        N=len(states)
        index=np.full(1<<n,-1); index[states]=np.arange(N)
        parity=np.array([(-1)**i.bit_count() for i in range(1<<n)])
        rows=[];cols=[];values=[]
        for k,scale,ops in terms(m):
            col=np.arange(N);state=states.copy();sign=np.ones(N)
            for orb,create in reversed(ops):
                bit=1<<(n-orb-1);ok=(state&bit)==(0 if create else bit)
                state,col,sign=state[ok],col[ok],sign[ok]
                sign*=parity[state&((1<<n)-2*bit)];state^=bit
            rows.append(index[state]*N+col);cols.append(np.full(len(col),k));values.append(sign*scale)
        self.map=coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),
                            shape=(N*N,k+1)).tocsr()
        self.N=N

    def eig(self,v):
        return np.linalg.eigvalsh((self.map@v).reshape(self.N,self.N))


def dyadic(c):
    q=[float(v).as_integer_ratio() for v in c]
    d=max(b for _,b in q)
    return np.array([a*(d//b) for a,b in q],dtype=object),d


def row_integer(h,cut):
    return int(np.where(cut,abs(h),0).sum(axis=1).max())


def certified(num,den,b):
    top,bot=float(b).as_integer_ratio()
    assert num*bot<=den*top,(num/den,b)


def frozen_trace(solver,cases,vs,det):
    from scan import Layout
    rec=[];blind=None
    for s,v in zip(cases,vs):
        p=Layout(s);c=p.coefficients(s)
        q,d=dyadic(c);exact=p.scatter(p.synthesize(q))
        h=det.matrix(v)
        assembled=p.scatter(p.synthesize(c))
        assert np.max(abs(h-assembled))<1e-10
        ref=np.sort(np.linalg.svd(h,compute_uv=False))
        prev=None if solver.groups is None else row_integer(exact,solver.cut)/d
        vals,event,layout=solver.step(s)
        if blind is None: blind=BlockSpectrum(solver.groups)
        error=float(max(abs(vals-ref)))
        trunc=row_integer(exact,solver.cut);certified(trunc,d,solver.b)
        assert error/max(1.,ref[-1])<1e-9
        rec.append(dict(event=event,terms=len(c),layout=bool(layout),groups=len(solver.groups),
            bound=solver.b,preRow=prev,row=trunc/d,blind=float(max(abs(blind(assembled)-ref))),
            maxAbs=error,relative=error/max(1.,ref[-1])))
    return rec
