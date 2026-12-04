"""Measure the official PySCF FCI implementation alongside the native integral kernels."""
from statistics import median
from time import perf_counter_ns
from importlib.metadata import version
import json
import random
import ctypes
from cluster import HERE,np
from fes_costs import fast_hole,Determinants
from data import assemble
from fes_study import fe_inputs
from published import pauli_matrix
from pyscf import lib
from pyscf.fci import direct_spin1
from pyscf.fci import cistring


class CachedPySCF:
    """Call the two PySCF 2.15.1 FCI C kernels with fixed determinant addresses."""
    def __init__(self,nelec):
        a,b=nelec
        indices=np.arange(36)
        self.strings=[np.ascontiguousarray(cistring.addrs2str(6,n,i),dtype=np.int64)
                      for n,i in ((a,indices//6),(b,indices%6))]
        self.occ=[np.ascontiguousarray(cistring.gen_occslst(range(6),n),dtype=np.int32) for n in (a,b)]
        self.mat=np.zeros((36,36))
        self.diag=np.empty(36)
        self.j=np.empty((6,6));self.k=np.empty((6,6))
        self.ptr=lambda arr:ctypes.c_void_p(arr.ctypes.data)
        self.tril_args=tuple(self.ptr(arr) for arr in self.strings)+(ctypes.c_int(6),ctypes.c_int(36))
        self.diag_args=tuple(ctypes.c_int(v) for v in (6,6,6,a,b))+tuple(self.ptr(arr) for arr in self.occ)
        self.pm,self.pd,self.pj,self.pk=map(self.ptr,(self.mat,self.diag,self.j,self.k))

    def values(self,z):
        h=np.ascontiguousarray(z['h'],dtype=np.float64);g=np.ascontiguousarray(z['g'],dtype=np.float64)
        assert h.shape==(6,6) and g.shape==(6,6,6,6)
        self.mat.fill(0.)
        self.j[:]=np.einsum('iijj->ij',g);self.k[:]=np.einsum('ijji->ij',g)
        ph=self.ptr(h)
        direct_spin1.libfci.FCImake_hdiag_uhf(self.pd,ph,ph,self.pj,self.pj,self.pj,self.pk,self.pk,*self.diag_args)
        direct_spin1.libfci.FCIpspace_h0tril(self.pm,ph,self.ptr(g),*self.tril_args)
        np.fill_diagonal(self.mat,self.diag)
        return np.linalg.eigvalsh(self.mat,UPLO='L')+z['e']


def main():
    lib.num_threads(1)
    inputs=list(fe_inputs())
    out={}
    for sector,nelec in [('11',(1,1)),('51',(5,1))]:
        refs=[]
        for p,z,terms,_ in inputs:
            h,d=pauli_matrix(terms,sector=='51')
            refs.append(np.linalg.eigvalsh(np.array(h/d,float)))
        rng=random.Random(73031)
        modes=['kernel','pspace','cachedPySCF','tensor']+(['cachedSD'] if sector=='51' else [])
        observed={m:[] for m in modes}
        for _ in range(13):
            rng.shuffle(modes)
            for mode in modes:
                start=perf_counter_ns()
                det=Determinants() if mode=='cachedSD' else None
                cached=CachedPySCF(nelec) if mode=='cachedPySCF' else None
                solver=direct_spin1.FCISolver() if mode=='kernel' else None
                setup=(perf_counter_ns()-start)/1e6
                ms=[];errs=[]
                for (_,z,_,_),ref in zip(inputs,refs,strict=True):
                    start=perf_counter_ns()
                    if mode=='kernel':
                        spec,_=solver.kernel(z['h'],z['g'],6,nelec,nroots=36,pspace_size=36,ecore=z['e'])
                    elif mode=='pspace':
                        _,m=direct_spin1.pspace(z['h'],z['g'],6,nelec,np=36)
                        spec=np.linalg.eigvalsh(m)+z['e']
                    elif mode=='cachedSD': spec=np.linalg.eigvalsh(det.matrix(z))
                    elif mode=='cachedPySCF': spec=cached.values(z)
                    elif sector=='51':
                        m,shift=fast_hole(z)
                        spec=np.linalg.eigvalsh(m)+shift
                    else: spec=np.linalg.eigvalsh(assemble(z))
                    ms.append((perf_counter_ns()-start)/1e6)
                    err=float(max(abs(np.asarray(spec)-ref)))
                    assert err<1e-10,(sector,mode,err)
                    errs.append(err)
                observed[mode].append(dict(setup=setup,steps=ms,maxError=max(errs)))
        out[sector]=observed
        for mode,vs in observed.items():
            print(sector,mode,*[round(median(f(v) for v in vs),4) for f in (
                lambda v:v['setup']+v['steps'][0],lambda v:sum(v['steps'][1:]),
                lambda v:v['setup']+sum(v['steps']),lambda v:sum(v['steps']))],flush=True)
    (HERE/'pyscf-costs.json').write_text(json.dumps(dict(version=version('pyscf'),threads=lib.num_threads(),records=out),indent=1)+'\n')


if __name__=='__main__': main()
