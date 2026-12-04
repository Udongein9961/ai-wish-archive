"""Offline verification and matched end-to-end benchmarks on the pinned sampling frame."""
import argparse
import gc
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import platform
from random import Random
import sys
from time import perf_counter

from solvers import (np, Native, TwoHoles, ElectronMaps, cistring, direct_spin1, fillings,
                     groups, hole_to_native, values)
from fetch import CATALOG_SHA, eligible
from spin import SpinBlocks
import pyscf
import scipy

HERE = Path(__file__).resolve().parent


def inputs():
    source = (HERE/'catalog.json').read_bytes()
    assert sha256(source).hexdigest() == CATALOG_SHA
    rows = json.loads(source)['datasets']
    result = []
    for r in rows:
        if not eligible(r):
            continue
        name = r['id']
        path = HERE/'inputs'/(name+'.npz')
        assert sha256(path.read_bytes()).hexdigest()==r['integral_sha256']
        m,n,s = (r[k] for k in ('active_spatial_orbitals','active_electrons','spin_2S'))
        b = (n-s)//2
        with np.load(path,allow_pickle=False) as z:
            ref = z['reference_determinant']
            assert (sum(ref[::2]),sum(ref[1::2]))==(m-2,b)
            assert z['effective_active_electrons'].item()==n
            h,g = (np.ascontiguousarray(z[k],dtype=float) for k in ('one_body_integrals','two_body_integrals'))
            assert max(np.max(abs(g-g.transpose(p))) for p in [(1,0,2,3),(0,1,3,2),(2,3,0,1)])<1e-11
            result.append((name,m,b,h,g,z['core_constant'].item(),z['reference_energy'].item()))
    return rows,result


def verify(samples):
    out=[]
    rng=np.random.default_rng(370181)
    for name,m,b,h,g,e,published in samples:
        n=comb(m,2)*comb(m,b)
        ids,ph=hole_to_native(m,b)
        order,ref=direct_spin1.pspace(h,g,m,(m-2,b),np=n)
        assert np.array_equal(order,np.arange(n))
        oracle=np.linalg.eigvalsh(ref)+e
        errors={}
        for kind,cls in [('holes',TwoHoles),('native',Native),('electronMaps',ElectronMaps)]:
            mat=cls(m,b).matrix(h,g)
            peak=0.
            if kind=='electronMaps':
                ids2=np.array([cistring.str2addr(m,m-2,a)*comb(m,b)+cistring.str2addr(m,b,d)
                               for a in fillings(m,m-2) for d in fillings(m,b)])
            for j in range(n):
                if kind=='holes':
                    expected=ref[ids[j],ids]*ph[j]*ph
                elif kind=='electronMaps':
                    expected=ref[ids2[j],ids2]
                else:
                    expected=ref[j,:j+1]
                peak=max(peak,float(np.max(abs(mat[j,:len(expected)]-expected))))
            spec=np.linalg.eigvalsh(mat)+e
            errors[kind]=dict(matrix=peak,spectrum=float(max(abs(oracle-spec))))
            del mat
        sa=cistring.make_strings(range(m),m-2)
        sb=cistring.make_strings(range(m),b)
        ix,bound=groups(h,g,sa,sb)
        blockerr=float(max(abs(values(ref,ix)+e-oracle))) if ix else 0.
        spin=SpinBlocks(m,b)
        spinerr=float(max(abs(spin.values(ref,ix)+e-oracle)))
        assert spinerr<1e-9
        assert max(max(x.values()) for x in errors.values())<1e-9 and blockerr<1e-9
        # The perturbation breaks all nontrivial diagonal sign parities in this gauge.
        rot,_=np.linalg.qr(rng.normal(size=(m,m)))
        hr=rot.T@h@rot
        gr=np.einsum('abcd,ai,bj,ck,dl->ijkl',g,rot,rot,rot,rot,optimize=True)
        controls,_=groups(hr,gr,sa,sb)
        assert not controls
        row=dict(id=name,m=m,b=b,dim=n,minimum=float(oracle[0]),publisher=published,
                 publisherDelta=float(oracle[0]-published),errors=errors,
                 blocks=list(map(len,ix)) or [n],bound=bound,blockError=blockerr,
                 spinBlocks={s:u.shape[0] for s,u,_ in spin.maps},spinError=spinerr,
                 rotatedBlocks=len(controls) or 1)
        print(name,n,row['blocks'],row['publisherDelta'],errors,flush=True)
        out.append(row)
    return out


class CachedSD:
    """Unchanged full integral-to-determinant CSR from the previous experiments."""
    def __init__(self,m,b):
        sys.path.insert(0,str(HERE.parent/'orbital-scan'))
        from validate import SpinSector
        from chemistry import pairs
        self.ss=SpinSector(m,m-2,b)
        pq=pairs(m)
        self.one=tuple(np.array(pq).T)
        self.two=tuple(np.array([(*pq[i],*pq[j]) for i,j in pairs(len(pq))]).T)

    def matrix(self,h,g):
        v=np.r_[0.,h[self.one],g[self.two]]
        return (self.ss.map@v).reshape(self.ss.N,self.ss.N)


def measure(seq, methods, trials, seed):
    rng=Random(seed)
    _,m,b,*_=seq[0]
    n=comb(m,2)*comb(m,b)
    records=[]
    for rep in range(trials):
        order=methods.copy()
        rng.shuffle(order)
        for mode in order:
            gc.collect()
            start=perf_counter()
            cls={'holes':TwoHoles,'native':Native,'nativeParity':Native,'spinParity':Native,'electronMaps':ElectronMaps,
                 'cachedSD':CachedSD}.get(mode)
            plan=cls(m,b) if cls else None
            spin=SpinBlocks(m,b) if mode=='spinParity' else None
            if mode in ('nativeParity','spinParity'):
                sa=cistring.make_strings(range(m),m-2)
                sb=cistring.make_strings(range(m),b)
            setup=(perf_counter()-start)*1000
            ts=[];assembly=[];recognition=[];reference_sums=[]
            for _,_,_,h,g,e,_ in seq:
                start=perf_counter()
                mat=plan.matrix(h,g) if plan else direct_spin1.pspace(h,g,m,(m-2,b),np=n)[1]
                built=perf_counter()
                blocks=groups(h,g,sa,sb)[0] if mode in ('nativeParity','spinParity') else []
                ready=perf_counter()
                vals=(spin.values(mat,blocks) if spin else values(mat,blocks))+e
                end=perf_counter()
                ts.append((end-start)*1000)
                assembly.append((built-start)*1000)
                recognition.append((ready-built)*1000)
                reference_sums.append([float(vals[0]),float(vals[-1])])
                del mat
            records.append(dict(rep=rep,mode=mode,setup=setup,steps=ts,assembly=assembly,
                                recognition=recognition,ends=reference_sums))
            del plan
        print('timing',m,rep+1,'/',trials,flush=True)
    refs=np.array(records[0]['ends'])
    assert all(np.max(abs(np.array(r['ends'])-refs))<1e-9 for r in records)
    return records


def workload(cases,m):
    seq=[]
    for cycle in range(12 if m==5 else 4 if m==6 else 2):
        for name,mm,b,h,g,e,ref in cases:
            # Site potentials are synthetic continuations in the supplied MO basis.
            field=cycle*1e-3*np.linspace(-1.,1.,m)
            seq.append((name,mm,b,np.ascontiguousarray(h+np.diag(field)),g,e,ref))
    return seq


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('stage',choices=['verify','small','large'])
    args=parser.parse_args()
    rows,samples=inputs()
    if args.stage=='verify':
        results=dict(total=len(rows),openShell=sum(r['spin_2S']>0 for r in rows),cases=verify(samples))
    else:
        results={}
        for m in ([5,6] if args.stage=='small' else [9]):
            cases=[s for s in samples if s[1]==m]
            # Same geometry may recur. No matrix, eigenspectrum or parity plan is memoized.
            seq=workload(cases,m)
            methods=['pspace','native','holes','electronMaps','nativeParity','spinParity']
            if m<=6:
                methods.append('cachedSD')
                # Import the earlier solver outside timed regions, as with PySCF.
                sys.path.insert(0,str(HERE.parent/'orbital-scan'))
                from validate import SpinSector
            results[m]=dict(sequence=[s[0] for s in seq],records=measure(seq,methods,7 if m<=6 else 3,52711+m))
    results['runtime']=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                            pyscf=pyscf.__version__,cpu=platform.processor(),threads=pyscf.lib.num_threads())
    (HERE/(args.stage+'.json')).write_text(json.dumps(results,indent=1)+'\n')


if __name__=='__main__':
    main()
