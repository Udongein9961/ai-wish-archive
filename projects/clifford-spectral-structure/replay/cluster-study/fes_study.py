"""Generate the FeS certificates, source comparisons and continuous-symmetry controls."""
from fractions import Fraction
from pathlib import Path
from copy import deepcopy
import gzip
import hashlib
import json
from cluster import HERE,certificate,integer_h,np,ratio
from check_cover import verify
from compact import compact_certificate
from published import pauli_matrix,words
from sector import distance,hole_integrals,spin_leak
from data import ROOT,cases,freeze_check,remix
from proof import certify, TOL


def fe_inputs():
    manifest={e['path']:e['sha256'] for e in json.loads((ROOT/'sources.json').read_bytes())}
    for name,p,z in cases(True):
        if name!='FeS': continue
        directory=next(ROOT.glob('raw/bqc/fes_*_r'+f'{p:.4f}'.replace('.','p')))
        mp=directory/'metadata.json'
        assert hashlib.sha256(mp.read_bytes()).hexdigest()==manifest[mp.relative_to(ROOT).as_posix()]
        terms,m=words(directory)
        assert m['active_space']['spin_2S']==4 and m['active_space']['active_electrons']==6
        assert m['geometry']['bond_length_angstrom']==p
        yield p,z,terms,m


def known_symmetry():
    # Exact eightfold-symmetric integrals with a deliberately degenerate partial trace.
    rng=np.random.default_rng(13870)
    pairs=[(i,j) for i in range(6) for j in range(i+1)]
    c=rng.integers(-4,5,(21,21));c=6*(c+c.T)
    bits=np.array([i in (0,2) for i in range(6)])
    g=np.zeros((6,6,6,6))
    for i,j,k,l in np.ndindex(g.shape):
        if not(bits[i]^bits[j]^bits[k]^bits[l]):
            g[i,j,k,l]=c[pairs.index((max(i,j),min(i,j))),pairs.index((max(k,l),min(k,l)))]/64
    h=np.diag([-4.,-2.,0.,0.,2.,4.])-sum(g[:,:,j,j] for j in range(6))/6
    z=dict(h=h,g=g,e=0.)
    return z,np.eye(6)[:,[0,2]]


def controls():
    records=[];z,v=known_symmetry()
    for seed in (None,1872,70011,3000101):
        zz,q=(z,np.eye(6)) if seed is None else remix(z,seed)
        ex=integer_h(zz)
        upper=certify(ex,dict(v=q.T@v,j=None))
        assert upper['accepted']
        c=certificate(ex,(2,));lo=Fraction(*c['ranks']['2']['lower'])
        assert c['cluster'] and float(lo)<=upper['upper']
        compact=compact_certificate(ex,(2,))['ranks']['2']['value']
        assert compact<=upper['upper']
        records.append(dict(source='planted',seed=seed,knownUpper=upper['upper'],computedLower=float(lo),compactLower=compact))
    previous=json.loads((HERE.parent/'plane-study/transfer.json').read_bytes())
    for name,p,z in cases(True):
        if name not in ('H6','CH2'): continue
        rank=2 if name=='CH2' else 3
        r=next(x for x in previous if x['name']==name and x['point']==p)
        ex=integer_h(z);v=np.array(r[f'rank{rank}']['fit']['v'])
        upper=certify(ex,dict(v=v,j=None))
        c=certificate(ex,(rank,))
        lo=Fraction(*c['ranks'][str(rank)]['lower'])
        assert upper['accepted'] and float(lo)<=upper['upper']
        compact=compact_certificate(ex,(rank,))['ranks'][str(rank)]['value']
        assert compact<=upper['upper']
        records.append(dict(source=name,point=p,rank=rank,knownUpper=upper['upper'],computedLower=float(lo),compactLower=compact))
    return records


def variants(p,z,terms,index):
    yield 'integrals11',integer_h(z)
    mixed,_=remix(z,59173+index)
    yield 'mixed11',integer_h(mixed)
    yield 'published11',pauli_matrix(terms,False)
    yield 'published51',pauli_matrix(terms,True)


def run():
    freeze_check()
    certificates=[];rows=[]
    for idx,(p,z,terms,m) in enumerate(fe_inputs()):
        imag=sum(Fraction(abs(c.imag)) for _,c in terms)
        sub=dict(variants(p,z,terms,idx))
        physical,shift=hole_integrals(z,True)
        spin=spin_leak(sub['published51'])
        native,den=sub['published51']
        val=np.linalg.eigvalsh(np.array(native/den,float))
        delta=distance(sub['published11'],sub['integrals11'],Fraction(z['e']))
        hole_delta=distance(sub['published51'],physical,shift)
        row=dict(point=p,source=m['system_id'],integralsHash=m['integrals']['sha256'],
                 pauliHash=m['hamiltonian']['sha256'],terms=len(terms),imaginaryBudget=float(imag),
                 spinLeak=float(spin),sourceDifference11=float(delta),sourceDifference51=float(hole_delta),
                 groundEnergyError=float(abs(val[0]-m['reference_energy_hartree'])),bounds={})
        for tag,h in sub.items():
            loss=(imag+spin if tag=='published51' else imag if tag=='published11' else Fraction(0))
            for suffix,generate in [('',certificate),('_compact',compact_certificate)]:
                c=generate(h)
                certificates.append(dict(point=p,kind=tag+suffix,certificate=c))
                corrected={k:Fraction(*r['lower'])-loss for k,r in c['ranks'].items()}
                row['bounds'][tag+suffix]=dict(lower={k:ratio(v) for k,v in corrected.items()},cluster=c['cluster'],
                                               excluded=all(v>TOL for v in corrected.values()))
        rows.append(row)
    packed=json.dumps(certificates,separators=(',',':')).encode()
    (HERE/'certificates.json.gz').write_bytes(gzip.compress(packed,mtime=0))
    output=dict(points=rows,controls=controls())
    (HERE/'results.json').write_text(json.dumps(output,indent=1)+'\n')
    print('All-rank exclusions',[(tag,sum(r['bounds'][tag]['excluded'] for r in rows)) for tag in sub])


def replay():
    records=json.loads(gzip.decompress((HERE/'certificates.json.gz').read_bytes()))
    index={(r['point'],r['kind']):r['certificate'] for r in records}
    results=json.loads((HERE/'results.json').read_bytes())['points']
    counts={};tamper=0
    for i,(p,z,terms,m) in enumerate(fe_inputs()):
        summary=results[i]
        assert p==summary['point'] and summary['pauliHash']==m['hamiltonian']['sha256']
        sources=dict(variants(p,z,terms,i))
        for tag,h in [*sources.items(),*((k+'_compact',h) for k,h in sources.items())]:
            proof=index.pop((p,tag))
            count=verify(h,proof)
            counts[tag]=counts.get(tag,0)+count
            loss=sum(Fraction(abs(c.imag)) for _,c in terms) if tag.startswith('published') else Fraction(0)
            if tag.startswith('published51'): loss+=spin_leak(h)
            for k,r in proof['ranks'].items():
                assert Fraction(*r['lower'])-loss==Fraction(*summary['bounds'][tag]['lower'][k])
            if i==0 and tag=='integrals11':
                for kind in ('missing leaf','inflated bound'):
                    broken=deepcopy(proof)
                    if kind=='missing leaf': broken['ranks']['2']['charts'][0]['leaves'].pop()
                    else: broken['ranks']['2']['lower']=[1,100]
                    try: verify(h,broken)
                    except AssertionError: tamper+=1
                    else: raise AssertionError('invalid proof accepted')
    assert not index and len(records)==112 and tamper==2
    print('Verified',len(records),'certificates;',counts,'intervals;',tamper,'invalid proofs rejected')


if __name__=='__main__':
    import sys
    if '--verify-only' not in sys.argv: run()
    replay()
