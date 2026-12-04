"""Independent exact parity bounds, integer-CAR controls and paired timing summaries."""
from fractions import Fraction
from hashlib import sha256
import json
from statistics import median

from study import (HERE,inputs,TwoHoles,Native,hole_to_native,values,groups,cistring,np,comb,
                   direct_spin1)
from spin import SpinBlocks


def algebra():
    rng=np.random.default_rng(71027)
    checks=[]
    for m in range(2,7):
        a=np.tril_indices(m)
        pairs=np.empty((m,m),int)
        pairs[a]=pairs[a[::-1]]=np.arange(len(a[0]))
        for b in range(m+1):
            d=rng.integers(-8,9,(m,m))
            h=np.ascontiguousarray(d+d.T,dtype=float)
            d=rng.integers(-8,9,(len(a[0]),len(a[0])))
            g=np.ascontiguousarray((d+d.T)[pairs[:,:,None,None],pairs],dtype=float)
            _,ref=direct_spin1.pspace(h,g,m,(m-2,b),np=comb(m,2)*comb(m,b))
            ids,sign=hole_to_native(m,b)
            new=TwoHoles(m,b).matrix(h,g)
            assert np.array_equal(new,ref[np.ix_(ids,ids)]*sign[:,None]*sign)
            checks.append([m,b])
    return checks


def certified(rows):
    rng=np.random.default_rng(21991)
    result={}
    for name,m,b,h,g,e,_ in rows:
        bits=1<<np.arange(m)
        one=bits[:,None]^bits
        two=one[:,:,None,None]^one
        allowed=np.unique(np.r_[one[abs(h)>1e-11],two[abs(g)>1e-11]]).tolist()
        masks=[s for s in range(1,1<<(m-1)) if all(not ((s&x).bit_count()%2) for x in allowed)]
        if not masks:
            continue
        odd=np.array([any((x&s).bit_count()%2 for s in masks) for x in range(1<<m)])
        exact=sum((2*Fraction.from_float(abs(x)) for x in np.r_[h[odd[one]],g[odd[two]]]),Fraction())
        assert exact <= Fraction(1,10**9)
        q,_=np.linalg.qr(rng.normal(size=(m,m)))
        hr=np.ascontiguousarray(q.T@h@q)
        gr=np.ascontiguousarray(np.einsum('abcd,ai,bj,ck,dl->ijkl',g,q,q,q,q,optimize=True))
        sa,sb=[cistring.make_strings(range(m),k) for k in (m-2,b)]
        ix,_=groups(hr,gr,sa,sb)
        assert not ix
        ref=values(Native(m,b).matrix(h,g),[])
        mat=Native(m,b).matrix(hr,gr)
        err=float(max(abs(SpinBlocks(m,b).values(mat,[])-ref)))
        assert err < 1e-9
        result[name]=dict(masks=masks,bound=[exact.numerator,exact.denominator],rotatedSpinError=err)
    return result


def describe(records):
    modes=sorted(set(r['mode'] for r in records))
    out={}
    for mode in modes:
        seq=sorted((r for r in records if r['mode']==mode),key=lambda r:r['rep'])
        totals=np.array([r['setup']+np.cumsum(r['steps']) for r in seq])
        repeat=[sum(r['steps'][1:]) for r in seq]
        out[mode]=dict(first=float(median(totals[:,0])),later=float(median(repeat)),total=float(median(totals[:,-1])),
                       q25=float(np.quantile(totals[:,-1],.25)),q75=float(np.quantile(totals[:,-1],.75)),
                       prefixes=np.median(totals,axis=0).tolist(),trials=len(seq))
    return out


def paired(records,left,right):
    def totals(mode):
        return np.array([r['setup']+np.cumsum(r['steps']) for r in
                         sorted((r for r in records if r['mode']==mode),key=lambda r:r['rep'])])
    delta=totals(left)-totals(right)
    neg=np.median(delta,axis=0)<0
    durable=next((k+1 for k in range(len(neg)) if all(neg[k:])),None)
    return dict(pair=[left,right],firstSustainedMedianPrefix=durable,
                finalWins=int(sum(delta[:,-1]<0)),trials=len(delta),
                finalDeltaQuartiles=np.quantile(delta[:,-1],[.25,.5,.75]).tolist())


def read(name):
    return json.loads((HERE/(name+'.json')).read_bytes())


def main():
    locked={
        'cluster-study/fes_costs.py':'be061cd184ad0d65191bb358264593dddabb0d9b27c6a628cbee18f27933333e',
        'cluster-study/domain_bench.py':'e58edf33d54b9b297d9273087fd9be79197b7d394f1472b18270ebb9cc5399d6',
        'orbital-scan/validate.py':'eb79c1b50324721d99a71aeeef7ce7ecb9bb1208224852848756498209340e84',
        'distorted-scan/chemistry.py':'dbc144e0d328b1a58ac363d1ba71eef0d426ca686fd3e58bfb24b16920008ec3'}
    assert all(sha256((HERE.parent/k).read_bytes()).hexdigest()==v for k,v in locked.items())
    rows,samples=inputs()
    open_shell=[r for r in rows if r['spin_2S']>0]
    old=sum(r['active_spatial_orbitals']==6 and r['active_electrons']==6 and r['spin_2S']==4 for r in open_shell)
    report=dict(catalog=len(rows),openShell=len(open_shell),frozenFeSShape=old,twoHole=len(samples),
                locked=locked,integerCases=algebra(),certified=certified(samples),timing={},comparisons={})
    for size,ms in [('small',[5,6]),('large',[9])]:
        fresh,adaptive=read(size),read('adaptive-'+size)
        for m in map(str,ms):
            for label,records in [('fresh'+m,fresh[m]['records']),('adaptive'+m,adaptive[m])]:
                report['timing'][label]=describe(records)
                pairs=[('holes','native')]
                if label.startswith('fresh'):
                    pairs.extend([('holes','electronMaps'),('spinParity','native')])
                else:
                    pairs.extend([('fieldSpin','fieldFull'),('fieldSpin','fieldParity'),('fieldParity','native')])
                report['comparisons'][label]=[paired(records,*p) for p in pairs]
    stretch=read('h5-scan')['records']
    report['timing']['stretch']=describe(stretch)
    report['comparisons']['stretch']=[paired(stretch,x,'nativeIrreps') for x in ('native','holes','fieldSpin','nativeParity','nativeTracked')]
    report['comparisons']['stretch'].append(paired(stretch,'nativeTracked','nativeParity'))
    report['cold']={name:describe(records) for name,records in read('cold').items()}
    (HERE/'summary.json').write_text(json.dumps(report,indent=1)+'\n')


if __name__=='__main__':
    main()
