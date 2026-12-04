"""Same input arrays and output spectra for diagonal-update reuse and fresh assembly."""
import argparse
from random import Random
from time import perf_counter
import gc
import json
from study import (HERE, inputs, workload, Native, TwoHoles, SpinBlocks, cistring,
                   fillings, groups, values, np, direct_spin1, comb, CachedSD)


class FieldReuse:
    """Keep blocks for each distinct (ERI, off-diagonal h); check exact byte equality."""
    def __init__(self,m,b,mode):
        self.native=Native(m,b)
        self.mode=mode
        self.spin=SpinBlocks(m,b) if mode=='fieldSpin' else None
        self.alpha=cistring.make_strings(range(m),m-2)
        self.beta=cistring.make_strings(range(m),b)
        places=np.arange(m)
        a=(self.alpha[:,None]>>places)&1
        d=(self.beta[:,None]>>places)&1
        self.occ=(a[:,None,:]+d[None,:,:]).reshape(-1,m)
        self.cache={}
        self.misses=0

    def spectrum(self,h,g):
        off=h.copy()
        np.fill_diagonal(off,0.)
        key=(g.tobytes(),off.tobytes())
        item=self.cache.get(key)
        if item is None:
            self.misses+=1
            mat=self.native.matrix(h,g)
            ix=groups(h,g,self.alpha,self.beta)[0] if self.mode!='fieldFull' else []
            if self.spin:
                parts=self.spin.blocks(mat,ix)
            elif ix:
                parts=((mat[np.ix_(k,k)],k) for k in ix)
            else:
                parts=[(mat.copy(),np.arange(len(mat)))]
            blocks=[(x,ids,x.diagonal().copy()) for x,ids in parts]
            item=h.diagonal().copy(),blocks
            self.cache[key]=item
            ev=[np.linalg.eigvalsh(x) for x,_,_ in blocks]
        else:
            base,blocks=item
            delta=self.occ @ (h.diagonal()-base)
            ev=[]
            for x,ids,diag in blocks:
                np.fill_diagonal(x,diag+delta[ids])
                ev.append(np.linalg.eigvalsh(x))
        return ev[0] if len(ev)==1 else np.sort(np.concatenate(ev))


def run(m,b,seq,trials):
    n=comb(m,2)*comb(m,b)
    reference=[]
    for _,_,_,h,g,e,_ in seq:
        _,mat=direct_spin1.pspace(h,g,m,(m-2,b),np=n)
        reference.append(np.linalg.eigvalsh(mat)+e)
        del mat
    modes=['native','holes','holeParity','fieldFull','fieldParity','fieldSpin']
    if m<=6:
        modes.append('cachedSD')
    rng=Random(117345+m)
    out=[]
    for rep in range(trials):
        rng.shuffle(modes)
        for mode in modes:
            gc.collect()
            start=perf_counter()
            if mode.startswith('field'):
                plan=FieldReuse(m,b,mode)
            elif mode.startswith('hole'):
                plan=TwoHoles(m,b)
                if mode=='holeParity':
                    sa=[((1<<m)-1)^s for s in fillings(m,2)]
                    sb=fillings(m,b)
            elif mode=='cachedSD':
                plan=CachedSD(m,b)
            else:
                plan=Native(m,b)
            setup=(perf_counter()-start)*1000
            ts=[];errors=[]
            for (_,_,_,h,g,e,_),target in zip(seq,reference,strict=True):
                start=perf_counter()
                if mode.startswith('field'):
                    v=plan.spectrum(h,g)+e
                else:
                    mat=plan.matrix(h,g)
                    ix=groups(h,g,sa,sb)[0] if mode=='holeParity' else []
                    v=values(mat,ix)+e
                    del mat
                ts.append((perf_counter()-start)*1000)
                errors.append(float(np.max(abs(target-v))))
            assert max(errors)<1e-9
            out.append(dict(rep=rep,mode=mode,setup=setup,steps=ts,maxError=max(errors),
                            misses=getattr(plan,'misses',None)))
            del plan
        print('adaptive',m,rep+1,'/',trials,flush=True)
    return out


def controls():
    _,samples=inputs()
    _,m,b,h,g,e,_=next(z for z in samples if z[1]==5)
    rng=np.random.default_rng(9182)
    s=rng.normal(size=(m,m))
    hh=h+1e-2*(s+s.T)
    q=rng.normal(size=(m,m))
    q+=q.T.copy()
    gg=np.ascontiguousarray(g+1e-4*np.einsum('ij,kl->ijkl',q,q))
    changed=[(h,g),(h+.01*np.eye(m),g),(hh,g),(hh,gg),(h-.03*np.eye(m),g)]
    checks={}
    for method in ('fieldFull','fieldParity','fieldSpin'):
        plan=FieldReuse(m,b,method)
        err=0.
        for hh,gg in changed:
            _,ref=direct_spin1.pspace(hh,gg,m,(m-2,b),np=comb(m,2)*comb(m,b))
            err=max(err,max(abs(np.linalg.eigvalsh(ref)-plan.spectrum(hh,gg))))
        assert err<1e-9 and plan.misses==3
        checks[method]=dict(maxError=err,misses=plan.misses,calls=len(changed))
    return checks


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('size',choices=['small','large'])
    size=parser.parse_args().size
    _,samples=inputs()
    out={'controls':controls()}
    for m in ([5,6] if size=='small' else [9]):
        cases=[s for s in samples if s[1]==m]
        out[m]=run(m,cases[0][2],workload(cases,m),7 if m<9 else 3)
    (HERE/f'adaptive-{size}.json').write_text(json.dumps(out,indent=1)+'\n')
