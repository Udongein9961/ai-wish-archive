"""Certified small gaps of the assembled pencil near crossings of its spin-labelled line."""
from fractions import Fraction as F
import json
from time import perf_counter_ns
import numpy as np
from scipy.linalg import null_space
from pyscf import fci
from balanced_inputs import molecular,chains
from cache_transfer import hydrogen
from curve_checks import sqrt_upper
from quadratic_checks import dyadic,add,scale
from rank_crossing import inertia
from projector_bench import HERE
from projector_response import SPAN,assemble


def signature(matrix):
    """Leading-minor signs with exact divisions. Pivoted rational fallback at zero."""
    a=matrix.copy()
    previous=1
    neg=0
    for i in range(len(a)):
        pivot=a[i,i]
        if not pivot:
            return inertia(matrix)
        neg+=int((pivot<0)!=(previous<0))
        sub=a[i+1:,i+1:]
        numer=pivot*sub-a[i+1:,i,None]*a[i,i+1:]
        # Bareiss divisibility follows from the determinant identity for minors.
        sub[:]=numer//previous
        previous=pivot
    return neg,0


class SpinLine:
    def __init__(self,h,v,n,sparse=False):
        # Applying S_minus to the all-alpha determinant in the archive's determinant order.
        z=np.fliplr(np.diag((-1)**np.arange(n))).ravel().astype(object)
        self.z=np.array(z,dtype=float)
        i=next(j for j in range(len(z)) if z[j])
        basis=np.eye(len(z),dtype=object)
        basis[i]-=z*z[i]
        basis=np.delete(basis,i,axis=1)
        self.reduced=[]
        self.leaks=[]
        self.coeff=[]
        for mat in (h,v):
            a,bits=dyadic(mat)
            az=a@z
            zz=z@az
            self.coeff.append(F(zz,n*(1<<bits)))
            self.leaks.append((n*az-zz*z,bits))
            g=n*a-zz*np.eye(len(z),dtype=object)
            if sparse:
                others=np.arange(len(z))!=i
                c=z[others]*z[i]
                term=np.outer(g[others,i],c)
                reduced=g[others][:,others]-term-term.T+g[i,i]*np.outer(c,c)
            else:
                reduced=basis.T@g@basis
            self.reduced.append((reduced,bits))
        leak_sq=[]
        for s in (-SPAN,SPAN):
            x,bits=add(self.leaks[0],scale(self.leaks[1],F(s)))
            leak_sq.append(F(x@x,n**3*(1<<(2*bits))))
        self.gap_cap=2*sqrt_upper(max(leak_sq))
        q=null_space(self.z[None,:])
        self.approx=[q.T@a@q-float(c)*np.eye(q.shape[1]) for a,c in zip((h,v),self.coeff)]
        self.counts={}

    def count(self,t):
        if t not in self.counts:
            a,_=add(self.reduced[0],scale(self.reduced[1],F(t)))
            self.counts[t]=signature(a)
        return self.counts[t]

    def brackets(self):
        hits=[]
        for left,right in ((-SPAN,0.),(0.,SPAN)):
            a,za=self.count(left)
            b,zb=self.count(right)
            if za or zb:
                raise ArithmeticError('sampled endpoint is itself a crossing')
            for k in range(min(a,b)+1,min(10,max(a,b))+1):
                l,r=left,right
                for _ in range(23):
                    mid=(l+r)*.5
                    m=np.count_nonzero(np.linalg.eigvalsh(self.approx[0]+mid*self.approx[1])<0)
                    if (m<k)==(a<k):
                        l=mid
                    else:
                        r=mid
                cl,zl=self.count(l)
                cr,zr=self.count(r)
                assert zl==zr==0 and (cl<k)!=(cr<k)
                hits.append(dict(k=k,l=l,r=r,counts=[cl,cr]))
        return hits


def cases():
    for seq in (molecular(),chains(True)):
        for name,p,_ in seq:
            yield name,p
    for tag,p,v,_ in hydrogen(((1,'H6shift'),)):
        yield f'{tag}_{p["r"]}',dict(p,direction=v)


def main():
    results={}
    for name,p in cases():
        n=len(p['h'])
        h,v=assemble(p)
        start=perf_counter_ns()
        line=SpinLine(h,v,n)
        prepare=perf_counter_ns()-start
        hits=line.brackets()
        elapsed=perf_counter_ns()-start
        for rec in hits:
            k=rec['k']
            t=(rec['l']+rec['r'])*.5
            _,a=fci.direct_spin1.pspace(p['h']+t*p.get('direction',p['h']),p['g'],n,(n-1,1),np=n*n)
            d=np.linalg.eigvalsh(a)
            rec['independentMidGap']=float(d[k]-d[k-1])
        results[name]=dict(support=n,counts=[line.count(t)[0] for t in (-SPAN,0.,SPAN)],
                           gapCap=str(line.gap_cap),coeff=list(map(str,line.coeff)),hits=hits,
                           prepareNs=prepare,totalNs=elapsed)
        print(name,results[name]['counts'],len(hits),float(line.gap_cap),flush=True)
    (HERE/'rank-spin-line.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__=='__main__':
    main()
