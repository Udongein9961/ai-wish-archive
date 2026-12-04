"""Spin-adapted determinant baseline and certified dispatch from Pauli coefficients."""
from inputs import np
from scipy.linalg import null_space,qr
from scipy.sparse import csr_matrix
from operator import itemgetter
from fast_direct import FastDirect


def spin_states(m,na,nb):
    amask=sum(1<<i for i in range(1,2*m,2))
    return np.array([i for i in range(4**m) if (i&amask).bit_count()==na and (i&~amask).bit_count()==nb],int)


def highest(m,a,b,states):
    # In the alternating alpha,beta convention, adjacent beta->alpha has positive sign.
    targets=spin_states(m,a+1,b-1)
    if not len(targets): return np.eye(len(states))
    rank={s:i for i,s in enumerate(targets)}
    plus=np.zeros((len(targets),len(states)))
    for j,s in enumerate(states):
        for k in range(m):
            bit=1<<(2*k)
            if s&(3*bit)==bit: plus[rank[s^(3*bit)],j]=1
    # Split by spatial occupation: S+ acts only within an occupancy pattern.
    patterns={}
    for j,s in enumerate(states):
        key=tuple(((int(s)>>(2*k))&3).bit_count() for k in range(m))
        patterns.setdefault(key,[]).append(j)
    cols=[]
    for group in patterns.values():
        part=plus[:,group];part=part[np.any(part!=0,axis=1)]
        q=null_space(part) if len(part) else np.eye(len(group))
        if q.shape[1]:
            full=np.zeros((len(states),q.shape[1]));full[group]=q;cols.append(full)
    basis=np.column_stack(cols)
    assert np.max(abs(plus@basis),initial=0)<1e-12
    assert np.max(abs(basis.T@basis-np.eye(basis.shape[1])),initial=0)<1e-12
    return basis


class SpinKernel:
    def __init__(self,m,det,jw):
        lookup=np.full(det.dim**2,-1); lookup[det.order]=np.arange(len(det.order))
        rows=[];mult=[];widths=[]
        for a in range(m+1):
            for b in range(a+1):
                states=spin_states(m,a,b);q=highest(m,a,b,states)
                size=len(states);w=q.shape[1]
                loc=lookup[det.dim*states[:,None]+states]
                tensor=det.transform[loc.ravel()].toarray().reshape(size,size,-1)
                projected=np.einsum('ia,ijk,jb->abk',q,tensor,q,optimize=True)
                rows.append(projected);mult.append(a-b+1);widths.append(w)
        assert sum(k*w for k,w in zip(mult,widths))==det.dim
        # Pack only lower triangles. Equal-size eigensystems use the same LAPACK call.
        order=np.argsort(widths,kind='stable')
        self.batches=[];maps=[];targets=[];multiplicity=[];count=0
        for w in sorted(set(widths)):
            ix=[i for i in order if widths[i]==w]
            i,j=np.tril_indices(w)
            for pos in ix:
                maps.append(rows[pos][i,j])
                multiplicity.extend([mult[pos]]*w)
                targets.extend(count+i*w+j);count+=w*w
            self.batches.append((count-len(ix)*w*w,count,len(ix),w))
        data=np.vstack(maps)
        self.native=csr_matrix(data)
        eye_ind=jw.words.index('I'*(2*m))
        # H_traceless(v) = H(0,v) - [identity Pauli coefficient of H(0,v)] I.
        eye_coef=jw.transform[eye_ind].toarray().ravel()[1:]
        diag=data[:,0]
        assert np.max(np.minimum(abs(diag),abs(diag-1)))<1e-12
        self.centered=csr_matrix(data[:,1:]-np.rint(diag)[:,None]*eye_coef)
        self.targets=np.array(targets);self.size=count;self.mult=np.array(multiplicity)
        self.widths=widths

    def spectrum(self,v,identity=None):
        packed=np.zeros(self.size)
        packed[self.targets]=(self.native if identity is None else self.centered)@v
        eig=[]
        for a,b,k,w in self.batches:
            s=packed[a:b]
            eig.append(s if w==1 else np.linalg.eigvalsh(s.reshape(k,w,w)).ravel())
        values=np.concatenate(eig)
        if identity is not None: values+=identity
        return np.sort(np.repeat(abs(values),self.mult))


class Decoder:
    def __init__(self,jw):
        self.identity='I'*jw.n
        nonidentity=[i for i,w in enumerate(jw.words) if w!=self.identity]
        self.words=tuple(jw.words[i] for i in nonidentity)
        self.allowed=set(self.words)|{self.identity}
        self.encoder=jw.transform[nonidentity,1:].tocsr()
        dense=self.encoder.toarray()
        _,_,pivot=qr(dense.T,pivoting=True,mode='economic')
        self.pick=pivot[:dense.shape[1]]
        inv=np.linalg.inv(dense[self.pick])
        near=np.rint(inv*65536)/65536
        if np.array_equal(near@dense[self.pick],np.eye(len(inv))): inv=near
        assert np.max(abs(inv@dense[self.pick]-np.eye(len(inv))))<1e-11
        self.decoder=csr_matrix(inv)
        gamma=4*np.finfo(float).eps*np.diff(self.encoder.indptr)
        self.rounding=np.asarray(abs(self.encoder).T@gamma)


class Dispatch:
    def __init__(self,decoder,kernel):
        self.d=decoder;self.kernel=kernel;self.support=None
        self.fallback=None

    def step(self,s):
        terms=s['terms'];d=self.d
        if self.support!=terms.keys():
            self.support=set(terms)
            self.full=all(w in terms for w in d.words)
            self.get=itemgetter(*d.words) if self.full else None
            self.extra=tuple(self.support-d.allowed)
        c=np.asarray(self.get(terms)) if self.full else np.fromiter((terms.get(w,0.) for w in d.words),float,len(d.words))
        v=d.decoder@c[d.pick]
        fitted=d.encoder@v
        residual=float(abs(fitted-c).sum()+sum(abs(terms[w]) for w in self.extra))
        # abs(subtraction), the dot products and nonnegative sums have outward margins.
        self.b=float(np.nextafter((residual+d.rounding@abs(v))*
                         (1+8*(len(c)+len(self.extra)+len(v)+1)*np.finfo(float).eps),np.inf))
        if self.b<=1e-10:
            return self.kernel.spectrum(v,terms.get(d.identity,0.)),'certified'
        if self.fallback is None: self.fallback=FastDirect()
        return self.fallback.step(s)[0],'fallback'
