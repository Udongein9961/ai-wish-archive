"""Audit the nested mesh, original counterexamples, limiting bounds, and long-stream error."""
from bisect import bisect_left
from fractions import Fraction as F
import gzip
import json
import numpy as np
from projector_bench import HERE,grid,reference,stats
from projector_refine_bench import fields,external
from projector_refine_long import stream,summarize
from projector_two_sided_bench import errors
from projector_two_sided import INTERVALS,build_moving,CLUSTERS,SPAN
from projector_refine import Refine,JetCache,orth_output
from projector_bernstein import Bernstein,RADIUS
from projector_bernstein_verify import replay
from projector_response import assemble,polynomial


def cell_index(t,mid,width):
    x=(F(t)-F(mid))/F(width)
    return sum(x>RADIUS*F(2*j-4,4) for j in (1,2,3))


def stage_chart(h,v,lr,cache,reuse):
    l,r=lr
    training={t:np.linalg.eigh(h+t*v) for t in lr}
    return cache.build(l,r,training) if reuse else build_moving(h,v,l,r,list(training.values()),3)


def inspect_routes(cert,ts,routes):
    assert len(cert['ends'])==len(cert['lookup']) and cert['ends'][-1]==SPAN
    assert np.all(np.diff([-SPAN]+cert['ends'])>0)
    stages=cert['stages']
    bank=[]
    seen=set()
    for level,stage in enumerate(stages):
        pts={t for lr in stage['intervals'] for t in lr}
        assert len(pts-seen)==stage['newNodes']
        seen.update(pts)
        for lr,en,caps in zip(stage['intervals'],stage['enabled'],stage['caps'],strict=True):
            assert all(max(F(a),F(b),2*F(a)+F(b))<F(1,10**6) for (a,b),ok in zip(caps,en,strict=True) if ok)
            bank.append((lr,en,level))
    def check(t):
        expected=-1
        base=0
        for stage in stages:
            ends=[r for l,r in stage['intervals']]
            k=bisect_left(ends,t)
            if k<len(ends):
                l,r=stage['intervals'][k]
                if l<t or l==t==-SPAN:
                    j=cell_index(t,(l+r)*.5,(r-l)*.5)
                    if stage['enabled'][k][j]:
                        expected=k+base
                        break
            base+=len(ends)
        actual=cert['lookup'][bisect_left(cert['ends'],t)]
        assert expected==actual
        return 'direct' if actual<0 else 'base' if bank[actual][2]==0 else 'refined'
    assert [check(t) for t in ts]==routes
    edges={float(x) for e in cert['ends'][:-1] for x in (np.nextafter(e,-np.inf),e,np.nextafter(e,np.inf))}
    for t in edges:
        check(t)
    return sorted(edges)


def audit():
    record=json.loads((HERE/'projector-refine.json').read_bytes())
    with gzip.open(HERE/'projector-refine-times.json.gz','rt') as f:
        raw=json.load(f)
    long=json.loads((HERE/'projector-refine-long.json').read_bytes())
    with gzip.open(HERE/'projector-refine-long-times.json.gz','rt') as f:
        long_raw=json.load(f)
    ts=grid()*10
    assert np.array_equal(raw['grid'],ts) and np.array_equal(long_raw['grid'],stream())
    prior=json.loads((HERE/'projector-two-sided.json').read_bytes())['cases']
    report={}
    for n,p,o in [*fields(),*external()]:
        h,v=assemble(p)
        c=record['cases'][n]
        runs=raw['cases'][n]
        assert len(runs)==5 and stats([runs])==c['stats']
        assert all(len(m['query'])==2049 and min(m['query'])>0 for row in runs for m in row.values())
        checks={}
        memo={}
        for label,m in c['methods'].items():
            if label not in ('one','two','inherit','economical','medium','deep'):
                continue
            cert=m['certificates']
            edges=inspect_routes(cert,ts,m['routes'])
            checks[label]=dict(boundaryTests=len(edges),exact=[])
            if n in prior:
                bad=prior[n]['forced']['hermite7']['failures']
                checks[label]['originalFixed']=sum(m['routes'][k]!='direct' for k in bad)
            reuse=label in ('economical','medium','deep')
            jc=JetCache(h,v,4) if reuse else None
            for level,stage in enumerate(cert['stages']):
                pairs=[(2*cap[0]+cap[1],i,j) for i,row in enumerate(stage['caps']) for j,cap in enumerate(row)
                       if stage['enabled'][i][j]]
                if not pairs:
                    continue
                # Replay every accepted new control cell of the fixed-parent repair on the development case.
                selected=pairs if label=='two' and level else [max(pairs)]
                for _,i,j in selected:
                    lr=tuple(stage['intervals'][i])
                    outer=None
                    if label=='inherit' and level:
                        outer=next(q for q in INTERVALS if q[0]<=lr[0] and lr[1]<=q[1])
                    key=(reuse,lr,j,outer)
                    if key not in memo:
                        chart=stage_chart(h,v,lr,jc,reuse)
                        memo[key]=replay(h,v,*lr,j,4,chart=chart,outer_interval=outer)
                    caps=memo[key]
                    assert all(value<=F(cap) for value,cap in zip(caps,stage['caps'][i][j],strict=True))
                    checks[label]['exact'].append([level,i,j,float(2*caps[0]+caps[1])])
        report[n]=dict(checks=checks,distinctExact=len(memo))
        if n in long['cases']:
            runs=long_raw['cases'][n]
            assert len(runs)==5 and summarize(runs)==long['cases'][n]
            assert all(len(m['query'])==16385 and np.isfinite(m['query']).all() and min(m['query'])>0
                       for row in runs for m in row.values())
            solvers={k:Refine(h,v,o,4,depth,False,True) for k,depth in [('economical',2),('medium',3),('deep',4)]}
            solvers['fixed']=Bernstein(h,v,o,4,True)
            peaks={k:np.zeros(3) for k in solvers}
            for batch in np.array_split(stream(),128):
                refs=reference(p,batch,o)
                for k,solver in solvers.items():
                    peak=np.max([errors(solver.values(t),ref) for t,ref in zip(batch,refs,strict=True)],axis=0)
                    peaks[k]=np.maximum(peaks[k],peak)
            assert all(np.isfinite(x).all() and max(x)<1e-6 for x in peaks.values())
            report[n]['longPeak']={k:v.tolist() for k,v in peaks.items()}
        print(n,report[n]['distinctExact'],flush=True)
    (HERE/'projector-refine-replay.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    audit()

