"""Test whether large accepted blocks recover ordinary spin and reflection sectors."""
import json
from random import Random
from statistics import median

from cache_transfer import (HERE, COUNT, SPAN, grid, hydrogen, trial, full, np, audit_blocks,
                            fixed_cap, ClusterPencil, FixedPencil, AffineHole)
from cluster_pencil import CenterPencil
from response import spin_parts
from experiment import cistring


class Wide(ClusterPencil):
    # Require at least one genuine split of the 36-level matrix.
    block_limit=35


class Packed:
    def __init__(self,parts):
        self.batches=[]
        for n in sorted({len(h) for h,_ in parts}):
            a,b=zip(*[(h,v) for h,v in parts if len(h)==n])
            self.batches.append((n,np.stack(a),np.stack(b)))

    def values(self,t,e):
        roots=[]
        for n,h,v in self.batches:
            mat=h+t*v
            roots.append(mat[:,0,0] if n==1 else np.linalg.eigvalsh(mat).ravel())
        if len(self.batches)==1 and len(self.batches[0][1])==1:
            return roots[0]+e
        return np.sort(np.concatenate(roots))+e


def packed(p,v,mode):
    fixed=(CenterPencil if mode=='center' else FixedPencil)(p,SPAN,direction=v)
    if mode=='spin':
        parts=spin_parts(p,fixed.h,fixed.v,fixed.groups,'csf')
    else:
        h,s=fixed.transformed
        parts=[(h[np.ix_(ix,ix)],s[np.ix_(ix,ix)]) for ix in fixed.groups]
    return Packed(parts)


def spin_vector(n):
    # S_- applied to the fully alpha determinant, in ordered alpha/beta strings.
    state=np.zeros((n,n))
    for i,mask in enumerate(cistring.make_strings(range(n),n-1)):
        hole=(((1<<n)-1)^int(mask)).bit_length()-1
        state[i,hole]=(-1.)**hole/np.sqrt(n)
    return state.ravel()


def main():
    ts=grid()*10
    rng=Random(12571)
    cases=[]
    for tag,p,v,source in hydrogen(((0,'center'),(1,'shift'),(.5,'halfHoldout'))):
        f=CenterPencil(p,SPAN,direction=v)
        proof=fixed_cap(f)
        state=spin_vector(len(p['h']))
        overlap=[float(abs(f.basis[:,ix[0]]@state)) for ix in f.groups if len(ix)==1]
        assert max(overlap)>1-1e-9
        err=[float(np.linalg.norm(m@state-(state@m@state)*state)) for m in (f.h,f.v)]
        assert max(err)<1e-8
        refs=[full(p['h']+t*v,p['g'],p['e'],p['a'],p['b']) for t in ts]
        wide=Wide(p,SPAN,direction=v)
        audit=audit_blocks(wide)
        for segment in wide.segments:
            if segment is not None and len(segment.groups) in (2,3):
                assert any(len(g)==1 and abs(segment.vectors[1][:,g[0]]@state)>1-1e-9
                           for g in segment.groups)
        narrow=ClusterPencil(p,SPAN,direction=v)
        modes={'hole':lambda:AffineHole(p,direction=v),'wide':lambda:Wide(p,SPAN,direction=v)}
        modes.update({m:lambda m=m:packed(p,v,m) for m in ('native','center','spin')})
        runs=[]
        for _ in range(5):
            order=list(modes)
            rng.shuffle(order)
            runs.append({m:trial(lambda:(m,modes[m]()),COUNT,ts,refs,p['e']) for m in order})
        expected=packed(p,v,'spin')
        spin_sizes=sorted(n for n,b,_ in expected.batches for _ in b)
        assert spin_sizes==sorted(map(len,f.groups))
        cases.append(dict(tag=tag,r=p['r'],source=source,wideProof=audit,staticProof=proof,
                          spinSizes=spin_sizes,spinOverlap=overlap,spinResidual=err,
                          narrowFull=all(s is not None for s in narrow.segments),runs=runs))
    stats={}
    for tag in ('center','shift','halfHoldout'):
        rows=[c for c in cases if c['tag']==tag]
        stats[tag]={}
        for m in rows[0]['runs'][0]:
            stats[tag][m]={k:median(sum(c['runs'][i][m]['ms'][k] for c in rows)
                                      for i in range(5)) for k in ('1','2049')}
    (HERE/'h6-spin.json').write_text(json.dumps(dict(seed=12571,cases=cases,ms=stats),
                                                indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
