"""Construct reproducible three-orbital restrictions of the published qubit operators."""
from pathlib import Path
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import gzip
import hashlib
import json
import math
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'sector-study'))
from recover import masks,np
from reflection import STATES,Decoder,JordanWigner,doublet_fit,solve,BUDGET
from fast_mirror import Plan


def verify_lock():
    for name,h in [('reflection.py','4bc108abe6acc4faf1722d2e355b0238319bd8abbc9a54a9604a52ac6d73c03d'),
                   ('fast_mirror.py','d2061ae893043e31cbd477aa01f8f2178eb72cc8932e25997b474fbdcb6a30ed')]:
        assert hashlib.sha256((HERE.parent/'sector-study'/name).read_bytes()).hexdigest()==h


def sources():
    verify_lock()
    for entry in json.loads((HERE/'sources.json').read_bytes()):
        raw=gzip.decompress((HERE/'raw'/(Path(entry['path']).name+'.gz')).read_bytes())
        assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()==entry['sha']
        yield json.loads(raw)


def select_orbitals(eps,occ):
    m=len(eps)
    def gap(i,j): return abs(eps[i]-eps[j])
    i,j=min(((i,j) for i,j in combinations(range(m),2) if occ[2*i]==occ[2*j]),
            key=lambda ij: (gap(*ij),ij))
    rest=[a for a in range(m) if a not in (i,j)]
    one=[a for a in rest if all(a==b or occ[2*a]!=occ[2*b] or gap(a,b)>1e-3 for b in range(m))]
    a=min(one or rest,key=lambda k:(abs(eps[k]-(eps[i]+eps[j])/2),k))
    return sorted([i,j,a]),[i,j],gap(i,j)


def window(doc):
    meta=doc['data'];terms=doc['hamiltonian'];occ=meta['hf_array'];n=len(occ);m=n//2
    assert meta['qubit_encoding']=='JW' and occ[::2]==occ[1::2]
    alpha=meta['auxiliary_operators']['N_alpha']
    assert all(alpha['I'*i+'Z'+'I'*(n-i-1)]==-.5 for i in range(0,n,2))
    hf=int(''.join(map(str,occ)),2)
    diag=[(masks(w)[1],v) for w,v in terms.items() if set(w)<={'I','Z'}]
    def energy(s): return math.fsum(v*(-1)**((z&s).bit_count()) for z,v in diag)
    eh=energy(hf)
    eps=[(energy(hf^(1<<(n-1-2*i)))-eh)*(1-2*occ[2*i]) for i in range(m)]
    active,chosen,gap=select_orbitals(eps,occ)
    wires=[2*p+spin for p in active for spin in (0,1)]
    mask=sum(1<<(n-1-p) for p in wires); fixed=hf&~mask
    vals=defaultdict(Fraction)
    for w,c in terms.items():
        x,z=masks(w)
        if x&~mask: continue
        vals[''.join(w[k] for k in wires)]+=Fraction(c)*(-1)**((z&fixed).bit_count())
    low={w:float(c) for w,c in vals.items() if c}
    loss=sum(abs(v-Fraction(low.get(w,0.))) for w,v in vals.items())
    # Independent determinant embedding of all 16 sector occupations into the parent.
    states=[fixed|sum(((int(y)>>(5-k))&1)<<(n-1-wires[k]) for k in range(6)) for y in STATES]
    rank={s:k for k,s in enumerate(states)}
    ref=np.zeros((16,16))
    for word,c in terms.items():
        x,z=masks(word)
        if x&~mask: continue
        phase=(-1)**(word.count('Y')//2)
        for col,s in enumerate(states):
            if (s^x) in rank: ref[rank[s^x],col]+=phase*(-1)**((s&z).bit_count())*c
    return dict(n=6,terms=low,name=meta['molecule_id'],scale=meta['alpha'],group=meta['point_group'],
                hfConverged=meta['calculated_properties']['HF']['converged'],hfEnergyError=eh-meta['calculated_properties']['HF']['energy'],
                active=active,chosen=chosen,gap=gap,parentQubits=n,rounding=float(loss)),ref


def run():
    dec=Decoder(JordanWigner(3));out=[]
    for doc in sources():
        s,ref=window(doc)
        f=doublet_fit(s,dec)
        b,es,u,_=solve(s['terms'],f,True)
        assert np.array_equal(u.T@u,np.eye(16,dtype=int))
        oracle=np.linalg.eigvalsh(ref)
        er=float(max(abs(np.sort(np.concatenate(es))-oracle)))
        from reflection import matrix
        h=matrix(s['terms'],True)
        zero_bounds=[]
        for odd in range(3):
            mask=3<<(4-2*odd)
            sel=np.array([(int(v)&mask).bit_count()%2==1 for v in STATES])
            cross=abs(h[np.ix_(sel,~sel)])
            zero_bounds.append(float(max(max(cross.sum(0)),max(cross.sum(1)))))
        assembled=np.array(h,float)
        delta=float(np.max(abs(assembled-ref)))
        assert delta<3e-11
        out.append({k:v for k,v in s.items() if k!='terms'}|dict(pair=list(f[:2]),tanHalf=f[2],cubic=f[3],
            bound=float(b),accepted=float(b)+s['rounding']<=BUDGET,rawAxisBounds=zero_bounds,
            sourceMatrixError=delta,splitSpectrumError=er))
    out.sort(key=lambda s:(s['name'],s['scale']))
    (HERE/'frozen.json').write_text(json.dumps(out,indent=1)+'\n')
    for name in sorted({r['name'] for r in out}):
        ss=[r for r in out if r['name']==name]
        print(name,sum(r['accepted'] for r in ss),len(ss),'nearzero',sum(r['cubic']<1e-10 for r in ss),
              'axis',sum(min(r['rawAxisBounds'])<BUDGET for r in ss),'bounds',min(r['bound'] for r in ss),max(r['bound'] for r in ss))


if __name__=='__main__': run()
