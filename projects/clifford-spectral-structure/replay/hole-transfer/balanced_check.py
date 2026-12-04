"""Independent data checks, matched totals, and a same-partition quadratic ablation."""
import gzip
import json
from fractions import Fraction
from hashlib import sha256
from statistics import median
from time import perf_counter_ns
from bisect import bisect_left

from balanced_inputs import HERE,molecular,methylene,chains
from balanced_blocks import OneBatch,QuadraticBlocks,discover,certify,candidates
from balanced_scan import hit
from cache_transfer import grid,np,SPAN,full,FixedPencil
from dispatch_timing import summary


def main():
    result=json.loads((HERE/'balanced-results.json').read_bytes())
    assert sha256((HERE/'balanced_blocks.py').read_bytes()).hexdigest()==result['ruleHash']
    with gzip.open(HERE/'balanced-times.json.gz','rt') as f:
        raw=json.load(f)
    ts=grid()*10
    assert np.array_equal(ts,raw['grid'])
    rows={}
    for name,p,_ in [*molecular(),*methylene(),*chains(),*chains(True)]:
        reg=result['cases'][name]
        runs=raw['cases'][name]
        assert summary([runs],reg['costs']['prefix'])==reg['costs']
        assert len(runs['trials'])==5*len(reg['costs']['ms'])
        assert all(len(r['steps'])==2049 and np.isfinite(r['steps']).all() and r['maxError']<1e-9
                   for r in runs['trials'])
        v=p.get('direction',p['h'])
        model,leaves,_=discover(p,2,3,direction=v)
        base=reg['native']['sizes']
        for form in reg['routes'].values():
            seg=form['leaves']
            if seg:
                assert seg[0]['lo']==-SPAN and seg[-1]['hi']==SPAN
                assert all(a['hi']==b['lo'] for a,b in zip(seg,seg[1:]))
                assert all(s['lo']<s['hi'] and sum(s['sizes'])==sum(base) and hit(base,s['sizes']) and
                           Fraction(s['checked']['rationalUpper'])<Fraction(1,10**9) for s in seg)
        expected=reg['routes']['selected']['leaves']
        assert len(expected)==len(leaves)
        for row,archived in zip(leaves,expected,strict=True):
            assert certify(row)==archived['checked']
        if not leaves:
            continue
        audit=[]
        for _ in range(3):
            start=perf_counter_ns()
            for row in leaves:
                certify(row)
            audit.append((perf_counter_ns()-start)*1e-6)
        plain=[]
        no_second=[]
        for row in leaves:
            d,b,c=row['model'][3:]
            args=(row['groups'],row['mid'],row['width'])
            plain.append(QuadraticBlocks(d,b,c,*args))
            no_second.append(OneBatch(d,b,np.zeros_like(c),*args))
        split=[r['hi'] for r in leaves]
        peak=np.zeros(3)
        for t in ts:
            j=bisect_left(split,t)
            ref=full(p['h']+t*v,p['g'],p['e'],p['a'],p['b'])
            chosen=model.values(t,p['e'])
            errors=[max(abs(chosen-ref)),max(abs(chosen-plain[j].values(t,p['e']))),
                    max(abs(no_second[j].values(t,p['e'])-ref))]
            assert np.isfinite(errors).all()
            peak=np.maximum(peak,errors)
        assert peak[0]<1e-9 and peak[1]<1e-9
        rows[name]=dict(auditMs=median(audit),sampleMax=peak[0],packingDifference=peak[1],
                        deletingQuadraticMax=peak[2])
    assert set(raw['cases'])==set(result['cases'])
    for tag,archived in result['groups'].items():
        tags=('methylene','chains') if tag=='holdout' else (tag,)
        matching=[dict(trials=[x for x in raw['cases'][k]['trials'] if x['mode']!='sameSizes'])
                  for k,v in result['cases'].items() if v['tag'] in tags]
        assert summary(matching,archived['prefix'])==archived
    (HERE/'balanced-checks.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    fields={}
    for name,p,_ in chains(True):
        v=p['direction']
        f=FixedPencil(p,SPAN,direction=v)
        assert len(f.groups)==1
        d,u=np.linalg.eigh(f.h)
        s=u.T@(SPAN*f.v)@u
        n=len(candidates((s+s.T)*.5,d[:,None]-d,[len(d)]))
        strengths={}
        for divisor in (4,16,64):
            _,leaves,visits=discover(p,2,3,direction=v/divisor)
            strengths[str(divisor)]=dict(intervals=len(leaves),visits=visits,
                                         proofs=[certify(row) for row in leaves])
        fields[name]=dict(rootCandidates=n,reducedStrength=strengths)
    (HERE/'balanced-field-checks.json').write_text(json.dumps(fields,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
