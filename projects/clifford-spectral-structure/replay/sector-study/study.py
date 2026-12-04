"""Audit parent and reduced sources, test model transfer, and build independent scans."""
from recover import HERE, BUDGET, np, load, masks
from model import SectorModel, states_for, conserved, taper
from chemistry import JordanWigner
from corpus import oracle_parts
from scipy.sparse import csr_matrix
from fractions import Fraction
from itertools import product
import json
import gzip
import sys


def reference(terms):
    n=len(next(iter(terms)))
    d,h=oracle_parts(dict(n=n,domain='chem',terms=terms))
    return np.sort(np.linalg.svd(d+h,compute_uv=False))


def setup():
    data=load()
    records=json.loads((HERE/'witnesses.json').read_bytes())
    jws={}
    models={}
    for name,(parent,target) in data.items():
        rec=records[name]
        w=rec.get('witness',rec.get('approximate'))
        if w is None: continue
        if rec['n'] not in jws: jws[rec['n']]=JordanWigner(rec['n']//2)
        models[name]=(w,SectorModel(jws[rec['n']],w))
    return data,models


def verified(m,target,ref):
    v,b=m.candidate(target)
    exact=m.exact(target,v)
    assert exact<=Fraction(b)
    if b>BUDGET: return dict(bound=b,exact=float(exact),accepted=False)
    val=m.spectrum(v,target.get(m.identity,0.))
    assert len(val)==len(ref)
    error=float(np.max(abs(ref-val)))
    assert error < 1e-9
    return dict(bound=b,exact=float(exact),accepted=True,error=error)


def independent_parent_block(parent,w):
    # Evaluate each physical Pauli on occupation states, with no low Pauli synthesis.
    states=states_for(w)
    rank={int(s):i for i,s in enumerate(states)}
    ids=np.arange(len(states))
    phase=np.array([(-1)**(i&w['phase']).bit_count() for i in ids])
    mat=np.zeros((len(ids),len(ids)))
    for word,c in parent.items():
        x,z=masks(word)
        rows=np.array([rank.get(int(s)^x,-1) for s in states])
        hit=rows>=0
        vals=np.fromiter(((-1)**(int(s)&z).bit_count() for s in states),float,len(ids))
        mat[rows[hit],ids[hit]]+=c*(-1)**(word.count('Y')//2)*vals[hit]*phase[rows[hit]]*phase[hit]
    return mat


def crossing_entry(parent,states):
    """Exact magnitude of the largest matrix element between sector and complement."""
    from collections import defaultdict
    rank=set(map(int,states))
    elements=defaultdict(Fraction)
    for word,c in parent.items():
        x,z=masks(word)
        for j in rank:
            if (j^x) not in rank:
                sign=(-1)**(word.count('Y')//2+(j&z).bit_count())
                elements[j,j^x]+=sign*Fraction(c)
    return max(map(abs,elements.values()),default=Fraction(0))


def trajectories(models):
    names={'H2':'H1-He1_STO-3G_singlet','HeH+':'H1-He1_STO-3G_singlet',
           'H3+':'H3_STO-3G_singlet_1+','H4':'H1-He1_3-21G_singlet_1+'}
    all_points=[]
    for path in ('geometry-scan/scan.json.gz','distorted-scan/heh.json.gz'):
        all_points.extend(json.loads(gzip.decompress((HERE.parent/path).read_bytes())))
    runs={}; audit={}
    for s in all_points:
        name=s['molecule']; key=names[name]
        if key not in models:
            audit.setdefault(name,[]).append(dict(point=s['distance'],status='unavailable witness'));continue
        w,m=models[key]
        states=states_for(w)
        keep={};outs=[]
        for word,c in s['terms'].items():
            if conserved(word,states,w): keep[word]=c
            else: outs.append(Fraction(c))
        loss=sum(map(abs,outs))
        info=dict(point=s['distance'],sectorLeakage=float(loss),template=key)
        audit.setdefault(name,[]).append(info)
        if loss>Fraction(BUDGET):
            lower=crossing_entry(s['terms'],states)
            info['crossingLower']=float(lower)
            info['status']='parent violates sector' if lower>Fraction(BUDGET) else 'leakage inconclusive'
            continue
        low=taper(keep,w)
        ptr,idx,val=s['csr']
        matrix=csr_matrix((val,idx,ptr),shape=s['shape'])[states,:][:,states].toarray()
        ref=np.sort(np.linalg.svd(matrix,compute_uv=False))
        row=verified(m,low,ref)
        info.update(row,status='accepted' if row['accepted'] else 'model rejected')
        runs.setdefault(name,[]).append(dict(terms=low,n=len(w['sites']),point=s['distance'],template=key))
    return runs,audit


def main():
    data,models=setup()
    out=dict(molecules={},perturbations={},transfer={},scans={})
    sys.path.insert(0,str(HERE.parent/'orbital-scan'))
    from spin import Decoder
    from dispatch_test import exact_residual
    parent_decoders={}
    for name,(parent,target) in data.items():
        ref=reference(target)
        q=len(next(iter(target)))
        if name in models:
            w,m=models[name]
            rec=verified(m,target,ref)
            n=len(next(iter(parent)))
            if n not in parent_decoders: parent_decoders[n]=Decoder(JordanWigner(n//2))
            numerator,denominator=exact_residual(dict(terms=parent),parent_decoders[n])
            rec['parentSpinResidual']=numerator/denominator
            projected=independent_parent_block(parent,w)
            ds,hs=oracle_parts(dict(n=q,domain='chem',terms=target))
            rec.update(rank=m.rank,activeWords=len(m.words),largestBlock=max(m.widths),
                       totalSize=2**q,reps=sum(m.widths),parentMatrixError=float(abs(projected-ds-hs).max()),
                       parentSpectralError=float(max(abs(np.sort(np.linalg.svd(projected,compute_uv=False))-ref))))
            rec['parentCrossingLower']=float(crossing_entry(parent,states_for(w)))
            out['molecules'][name]=rec
            # Move one dependent in-model row when available. Independent parameters stay fixed.
            probe=next((s for s in m.words if s not in m.selected),None)
            if probe is None:
                probe=next(''.join(s) for s in product('IXZ',repeat=q) if ''.join(s) not in m.wordset)
            altered=[]
            for delta in (1e-13,1e-4):
                ts=dict(target)
                ts[probe]=ts.get(probe,0.)+delta
                v,b=m.candidate(ts)
                exact=m.exact(ts,v)
                assert exact<=Fraction(b)
                altered.append(dict(delta=delta,word=probe,bound=b,exact=float(exact),accepted=b<=BUDGET))
                assert (b<=BUDGET)==(delta<BUDGET), (name,delta,b)
            out['perturbations'][name]=altered
        # Blind transfer never reads the current parent, and excludes other bases of the same species.
        hits=[]
        for other,(_,m) in models.items():
            if name.split('_')[0]==other.split('_')[0] or len(m.identity)!=q: continue
            rec=verified(m,target,ref)
            hits.append(dict(template=other,**rec))
        out['transfer'][name]=hits
    runs,out['scans']=trajectories(models)
    (HERE/'validation.json').write_text(json.dumps(out,indent=1)+'\n')
    print('paired models',[(k,round(v['exact'],16),v['rank'],v['largestBlock']) for k,v in out['molecules'].items()])
    print('blind transfer',{k:[t['template'] for t in v if t['accepted']] for k,v in out['transfer'].items()})
    print('geometry scans',{k:(sum(t['status']=='accepted' for t in v),len(v)) for k,v in out['scans'].items()})


if __name__=='__main__': main()
