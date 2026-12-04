"""Independent Jordan-Wigner and determinant expansions of real spatial integrals."""
from common import HERE
from collections import defaultdict
from itertools import product
import numpy as np
from scipy.sparse import coo_matrix
from scan import physical_groups


def pairs(m):
    return [(i,j) for i in range(m) for j in range(i+1)]


def integrals_vector(const,h,g):
    pq=pairs(len(h))
    return np.array([const]+[h[i,j] for i,j in pq]+[g[*pq[a],*pq[b]] for a,b in pairs(len(pq))])


def terms(m):
    pq=pairs(m)
    pair_id={tuple(sorted(key)):i for i,key in enumerate(pq)}
    eri_id={tuple(sorted(key)):i for i,key in enumerate(pairs(len(pq)))}
    yield 0,1.,()
    for p,q in product(range(m),repeat=2):
        k=1+pair_id[tuple(sorted((p,q)))]
        for spin in range(2):
            yield k,1.,((2*p+spin,True),(2*q+spin,False))
    for p,q,r,s in product(range(m),repeat=4):
        a,b=(pair_id[tuple(sorted(t))] for t in ((p,q),(r,s)))
        k=1+len(pq)+eri_id[tuple(sorted((a,b)))]
        for u,v in product(range(2),repeat=2):
            yield k,0.5,((2*p+u,True),(2*r+v,True),(2*s+v,False),(2*q+u,False))


def canonical_word(x,z,n):
    return ''.join('IXZY'[((x>>i)&1)+2*((z>>i)&1)] for i in reversed(range(n)))


class JordanWigner:
    def __init__(self,m):
        n=2*m
        dim=1<<n
        weights=defaultdict(float)
        for k,scale,ops in terms(m):
            basis={(0,0):scale}
            for orb,create in ops:
                bit=1<<(n-orb-1)
                string=dim-2*bit
                nxt=defaultdict(float)
                for (x,z),v in basis.items():
                    signed=v*(-0.5 if z&bit else 0.5)
                    nxt[x^bit,z^string]+=signed
                    nxt[x^bit,z^string^bit]+=signed if create else -signed
                basis=nxt
            for key,v in basis.items():
                weights[key,k]+=v
        labels=sorted({key for (key,k),v in weights.items() if v})
        rank={key:i for i,key in enumerate(labels)}
        self.words=[canonical_word(x,z,n) for x,z in labels]
        rows,cols,values=[],[],[]
        for ((x,z),k),v in weights.items():
            if v:
                count=(x&z).bit_count()
                assert count%2==0
                rows.append(rank[x,z])
                cols.append(k)
                values.append(v*(-1)**(count//2))
        self.transform=coo_matrix((values,(rows,cols))).tocsr()
        self.n=n

    def case(self,v):
        c=self.transform@v
        return dict(n=self.n,terms={w:float(x) for w,x in zip(self.words,c) if x})


class Determinants:
    """Layout and sparse map for all particle/spin sectors; no Pauli expansion."""
    def __init__(self,m):
        n=2*m
        dim=1<<n
        by_size=defaultdict(list)
        for ix in physical_groups(n):
            by_size[len(ix)].append(ix)
        self.blocks=[]
        order=[]
        for width,groups in by_size.items():
            g=np.array(groups)
            self.blocks.append((len(g),width))
            order.extend((dim*g[:,:,None]+g[:,None,:]).ravel())
        self.order=np.array(order)
        position=np.full(dim**2,-1)
        position[self.order]=np.arange(len(order))
        parity=np.array([(-1)**i.bit_count() for i in range(dim)],dtype=np.int8)
        rows,cols,values=[],[],[]
        for k,scale,ops in terms(m):
            initial=np.arange(dim)
            state=initial.copy()
            sign=np.ones(dim)
            for orb,create in reversed(ops):
                bit=1<<(n-orb-1)
                keep=(state&bit)==(0 if create else bit)
                initial,state,sign=initial[keep],state[keep],sign[keep]
                sign*=parity[state&(dim-2*bit)]
                state^=bit
            ix=position[state*dim+initial]
            assert np.all(ix>=0)
            rows.extend(ix)
            cols.extend([k]*len(ix))
            values.extend(sign*scale)
        self.transform=coo_matrix((values,(rows,cols)),shape=(len(order),k+1)).tocsr()
        self.transform.eliminate_zeros()
        self.dim=dim

    def matrix(self,v):
        a=np.zeros(self.dim**2)
        a[self.order]=self.transform@v
        return a.reshape(self.dim,self.dim)

    def spectrum(self,v):
        packed=self.transform@v
        vals=[]
        start=0
        for count,width in self.blocks:
            end=start+count*width**2
            block=packed[start:end]
            vals.append(block if width==1 else np.linalg.eigvalsh(block.reshape(count,width,width)).ravel())
            start=end
        return np.sort(abs(np.concatenate(vals)))
