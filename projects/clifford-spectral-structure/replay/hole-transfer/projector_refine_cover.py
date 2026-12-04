"""Independent interval-union proof and tests at the transitions of the fully covered models."""
from bisect import bisect_left
from fractions import Fraction as F
import gzip
import json
import numpy as np
from projector_bench import HERE,reference,stats,grid
from projector_refine_bench import fields,heldout
from projector_refine_wide import wide_stream,summarize
from projector_bernstein import RADIUS
from projector_refine import JetCache,Refine
from projector_refine_verify import stage_chart
from projector_bernstein_verify import replay
from projector_two_sided_bench import errors
from projector_response import SPAN,assemble,orth_output,polynomial,output as projectors


def verify_full(h,v,p,o,cert,stream_checks,polish=False):
    cache=JetCache(h,v,4)
    segments=[]
    bank=[]
    exact=[]
    used=set(cert['lookup'])
    total=0
    used.discard(-1)
    nodes=set()
    for depth,st in enumerate(cert['stages']):
        additions={t for lr in st['intervals'] for t in lr}-nodes
        assert len(additions)==st['newNodes']
        nodes.update(additions)
        choices=[]
        for i,(lr,en,caps) in enumerate(zip(st['intervals'],st['enabled'],st['caps'],strict=True)):
            l,r=lr
            # Rebuild only models that participate in the dispatched cover.
            if total+i in used:
                a,m=stage_chart(h,v,lr,cache,True)
                assert m is not None
                mid,width=F(a['mid']),F(a['width'])
                bank.append((a,m))
            else:
                bank.append(None)
            if not any(en):
                continue
            if total+i not in used:
                continue
            for j,ok in enumerate(en):
                if not ok:
                    continue
                qa,qb=map(F,caps[j])
                assert 2*qa+qb<F(1,10**6)
                lo=max(F(l),mid+width*RADIUS*F(j-2,2))
                hi=min(F(r),mid+width*RADIUS*F(j-1,2))
                segments.append((lo,hi,total+i))
                choices.append((2*qa+qb,i,j))
        if choices:
            # Replay the limiting used-model cell of each depth, and all accepted
            # cells on used models at the final depth where the last hole disappears.
            chosen=choices if depth==len(cert['stages'])-1 else [max(choices)]
            for _,i,j in chosen:
                l,r=st['intervals'][i]
                cap=replay(h,v,l,r,j,4,chart=bank[total+i],weyl=True)
                assert all(z<=F(ub) for z,ub in zip(cap,st['caps'][i][j],strict=True))
                exact.append([depth,i,j,float(2*cap[0]+cap[1])])
        total+=len(st['intervals'])
    end=F(-SPAN)
    gaps=[]
    for l,r,_ in sorted(segments):
        if l>end:
            gaps.append([str(end),str(l)])
        end=max(end,r)
    if end<F(SPAN):
        gaps.append([str(end),str(F(SPAN))])
    # Prove the returned model covers every representable query in its assigned run.
    for l,r,k in zip([-SPAN]+cert['ends'][:-1],cert['ends'],cert['lookup'],strict=True):
        if k<0:
            continue
        first=F(l) if l==-SPAN else F(np.nextafter(l,np.inf))
        last=F(r)
        intervals=sorted((a,b) for a,b,idx in segments if idx==k)
        covered=first
        assert any(a<=first<=b for a,b in intervals)
        for a,b in intervals:
            if a<=covered:
                covered=max(covered,b)
        assert covered>=last
    def output(t):
        k=cert['lookup'][bisect_left(cert['ends'],t)]
        if k<0:
            u=np.linalg.eigh(h+t*v)[1]
            return projectors(u[:,:1],u[:,1:5],o)
        a,m=bank[k]
        x=(t-a['mid'])/a['width']
        return orth_output(*(polynomial(y,x) for y,_ in m),o)
    points={s for t in cert['ends'][:-1] for s in (np.nextafter(t,-np.inf),t,np.nextafter(t,np.inf))}
    points.update(stream_checks)
    points=sorted(points)
    deployed=Refine(h,v,o,4,18,reuse=True,weyl=True,polish=polish)
    assert cert['ends']==deployed.ends and cert['lookup']==deployed.lookup
    peak=np.zeros(3)
    operator_peak=np.zeros(3)
    discrepant=[]
    for part in np.array_split(points,max(1,len(points)//128)):
        refs=reference(p,part,o)
        for t,y in zip(part,refs,strict=True):
            pred=deployed.values(t)
            if deployed.route!='direct':
                assert max(errors(pred,output(t)))<1e-11
            err=errors(pred,y)
            operator_peak=np.maximum(operator_peak,errors(pred,y,True))
            peak=np.maximum(peak,err)
            if max(err)>=1e-6:
                vals,u=np.linalg.eigh(h+t*v)
                direct=projectors(u[:,:1],u[:,1:5],o)
                discrepant.append(dict(t=float(t),operatorVsIndependent=errors(direct,y,True).tolist(),
                                       modelVsOperator=errors(pred,direct,True).tolist(),
                                       modelVsIndependent=errors(pred,y,True).tolist(),
                                       gaps=[vals[1]-vals[0],vals[5]-vals[4]]))
    assert np.isfinite(peak).all() and np.isfinite(operator_peak).all() and max(operator_peak)<1e-6
    return dict(realGaps=gaps,nodes=len(nodes),segments=len(segments),maxDepth=len(cert['stages'])-1,
                exact=exact,probed=len(points),frobeniusPeak=peak.tolist(),operatorPeak=operator_peak.tolist(),
                frobeniusOverBudget=discrepant)


def main():
    data=json.loads((HERE/'projector-refine-wide.json').read_bytes())['cases']
    controls=json.loads((HERE/'projector-refine-control.json').read_bytes())
    posthoc=json.loads((HERE/'projector-refine-polish.json').read_bytes())['cases']
    with gzip.open(HERE/'projector-refine-wide-times.json.gz','rt') as f:
        raw=json.load(f)
    with gzip.open(HERE/'projector-refine-control-times.json.gz','rt') as f:
        ct=json.load(f)
    with gzip.open(HERE/'projector-refine-polish-times.json.gz','rt') as f:
        pt=json.load(f)
    ts=wide_stream()
    assert np.array_equal(raw['grid'],ts) and np.array_equal(ct['grid'],10*grid())
    rng=np.random.default_rng(901753)
    sample=ts[rng.choice(len(ts),2049,replace=False)]
    report={}
    for n,p,o in [*fields(),*heldout(17/16,'seventeen-sixteenths')]:
        if '2.5@' not in n:
            continue
        h,v=assemble(p)
        if n in data:
            r=data[n]
            runs=raw['cases'][n]
            assert len(runs)==3 and summarize(runs)==r['stats']
            assert all(len(m['query'])==len(ts) and min(m['query'])>0 and np.isfinite(m['query']).all()
                       for row in runs for m in row.values())
            cert=r['certificate']
        else:
            cert=controls['cases'][n]['methods']['combined']['certificates']
        runs=ct['cases'][n]
        assert len(runs)==controls['rounds'] and stats([runs])==controls['cases'][n]['stats']
        report[n]=verify_full(h,v,p,o,cert,sample)
        if n in posthoc:
            card=posthoc[n]
            assert len(pt['cases'][n])==3 and stats([pt['cases'][n]])==card['stats']
            extra=[]
            for l,r in report[n]['realGaps']:
                extra.extend(np.linspace(float(F(l)),float(F(r)),257))
            pol=card['methods']['polished']['certificates']
            assert len(pol['stages'])==len(cert['stages'])
            assert all(a['intervals']==b['intervals'] for a,b in zip(pol['stages'],cert['stages'],strict=True))
            repaired=verify_full(h,v,p,o,pol,[*sample,*extra],True)
            assert not repaired['realGaps'] and repaired['nodes']==report[n]['nodes']
            report[n]['posthoc']=repaired
        print(n,report[n]['nodes'],len(report[n]['realGaps']),flush=True)
    (HERE/'projector-refine-cover.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()

