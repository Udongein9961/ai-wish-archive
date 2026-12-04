"""Compare every sector entry and eigenvalue against the independently archived CSR."""
import json
from data import HERE,NativeSector,ParityReuse,canonical,direct_spin1,groups,load,native_states,np,published,values
from routes import Exchange,NativeBlocks,SupportLookup,SwapTracker,csr_budget,csr_parts,spectrum


def leakage(ref,labels):
    coo=ref.tocoo()
    bad=labels[coo.row]!=labels[coo.col]
    return float(np.bincount(coo.row[bad],weights=abs(coo.data[bad]),minlength=ref.shape[0]).max())


def compare(seq):
    p=seq[0];a,b,ids=native_states(p);n=len(ids)
    native=NativeSector(p.m,p.a,p.b)
    bank=NativeBlocks(p.m,p.a,p.b)
    swap=Exchange(len(a))
    frozen=ParityReuse(a,b)
    lookup=SupportLookup(p.m,a,b)
    transport=SwapTracker(p.m,a,b)
    previous=None
    out=[]
    for p in seq:
        ref=p.ref.toarray()
        assert np.max(abs(ref-ref.T))<1e-12
        target=np.linalg.eigvalsh(ref)
        mat=native.matrix(p.h,p.g)
        mat=np.tril(mat)+np.tril(mat,-1).T
        residual=mat+p.e*np.eye(n)-ref
        matrix_error=float(np.max(abs(residual)))
        row_error=float(np.max(np.sum(abs(residual),axis=1)))
        assert row_error<1e-9,(p.r,row_error)
        old=frozen.searches
        held=frozen.step(p.h,p.g)
        fresh,_=groups(p.h,p.g,a,b)
        fast=lookup.step(p.h,p.g)
        repaired=transport.step(p.h,p.g)
        pub=published(ids,p.masks)
        graph=csr_parts(p.ref)
        layouts={'frozen':held,'fresh':fresh,'lookup':fast,'transport':repaired,'author':pub,
                 'graph':graph,'budgetGraph':csr_budget(p.ref)}
        canon={k:canonical(ix,n) for k,ix in layouts.items()}
        assert np.array_equal(canon['fresh'],canon['lookup'])
        s=(np.arange(n)%len(b))*len(b)+np.arange(n)//len(b)
        swap_bound=float(np.max(np.sum(abs(ref-ref[np.ix_(s,s)]),axis=1))/2)
        assert swap_bound<1e-9
        stats={}
        for k,ix in layouts.items():
            bound=leakage(p.ref,canon[k])
            v=values(mat,ix)+p.e
            err=float(max(abs(v-target)))
            assert bound<1e-9 and err<1e-9,(p.name,p.r,k,bound,err)
            stats[k]=dict(blocks=sorted(map(len,ix),reverse=True) or [n],cutRow=bound,spectrumError=err)
        err=float(max(abs(spectrum(bank.matrices(p.h,p.g,fast),p.e,swap)-target)))
        assert err<1e-9
        sig=canon['fresh']
        splitChange=previous is not None and not np.array_equal(previous,sig)
        previous=sig
        out.append(dict(r=p.r,sourceEnergy=p.fci,ground=float(target[0]),sourceRefGap=float(target[0]-p.fci),
                        matrixError=matrix_error,matrixRow=row_error,dim=n,shape=[p.m,p.a,p.b],
                        event='reuse' if old==frozen.searches else 'search' if held else 'fallback',
                        freshChange=splitChange,frozenMaximal=np.array_equal(sig,canon['frozen']),
                        transportEvent=transport.events[-1],transportPair=transport.swaps[-1] if transport.events[-1]=='swap' else None,
                        transportMaximal=np.array_equal(sig,canon['transport']),transportBound=transport.bound,
                        authorMatches=np.array_equal(sig,canon['author']),lookupBuilt=lookup.built,
                        heldBound=float(frozen.bounds[-1]),exchangeBound=swap_bound,exchangeError=err,layouts=stats))
        print(p.name,p.r,out[-1]['event'],len(held),len(fresh),len(pub),len(graph),flush=True)
    return out


if __name__=='__main__':
    report={name:compare(seq) for name,seq in load().items()}
    (HERE/'verified.json').write_text(json.dumps(report,indent=1)+'\n')
