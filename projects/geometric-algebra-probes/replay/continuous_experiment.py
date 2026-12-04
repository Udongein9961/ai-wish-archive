"""Reproduce continuous-field profile decisions and test hard cases at fixed shot budgets."""
import argparse
import json
from math import ceil
from pathlib import Path
from fractions import Fraction as F

from continuous_profile import Cover, S, classify, observed_interval, cell_bounds, tangent
from finite_experiment import PHI, profile_batch, witness_search
from reference_experiment import full_means, point_box, HT
from reference_readout import BOUND
from finite_readout import risk_certificate
import numpy as np


ROOT=Path(__file__).resolve().parent
OUT=ROOT/'continuous-profile-results.json'


def check_binomial_subclass():
    # With only a J mean the other two moments cannot improve KL, by parity data processing.
    cell=np.array([[[[100000,100000,100000],[0,0,0],[0,0,0]]]])
    rad=np.zeros((1,3),dtype=int)
    for j in (80000,200000,-50000):
        target=np.array([[j,0,0]])
        p=F(S+j,2*S)
        q=F(S+max(50000,min(150000,j)),2*S)
        center=err=F(0)
        for a,b in ((p,q),(1-p,1-q)):
            z=(a-b)/(a+b)
            center+=2*a*sum(z**(2*i+1)/(2*i+1) for i in range(16))
            err+=2*a*abs(z)**33/(33*(1-z*z))
        for method in (cell_bounds,tangent):
            lo,hi=method(cell,(target,target),rad,[1])
            assert int(lo[0])<=(center-err)*S*S<=(center+err)*S*S<=int(hi[0])


def audit_cover(cover,d,ticks):
    # Locate a signed off-mesh input and every corner used on its subdivision path.
    checks=0
    ts=np.array(ticks)*float(HT)
    for point in [(d,F(0)),(-d*F(17,23),d*F(3,29)),(-d*F(7,17),-d*F(14,19))]:
        v=full_means(point,ts)*S
        x,y=sorted(map(abs,point),reverse=True)
        i,j=[min(int(coord*8),ceil(d*8)-1) for coord in (x,y)]
        idx=i*(i+1)//2+j
        x0,y0=F(i,8),F(j,8)
        dx,dy=min(d-x0,F(1,8)),min(d-y0,F(1,8))
        for level in cover.levels:
            lo,hi,corner=np.moveaxis(level[idx],-1,0)
            ref=full_means((x0,y0),ts)*S
            assert np.all(lo-1e-4<=v) and np.all(v<=hi+1e-4)
            assert np.all(abs(ref-corner)<=cover.corner_pad+1e-4)
            checks+=v.size*2
            dx,dy=dx/2,dy/2
            a,b=int(x>=x0+dx),int(y>=y0+dy)
            idx=idx*4+2*a+b
            x0,y0=x0+a*dx,y0+b*dy
    return checks


def nominal(fields,h,ticks):
    return [point_box(fields,h,k) for k in ticks]


def shifted(rows,offset):
    return observed_interval([[(m+b-e,m+b+e) for (m,e),b in zip(row,bias)]
                              for row,bias in zip(rows,offset)])


def random_counts(means,shares,n,rng,reps):
    p=(1+means@PHI.T)/4
    assert p.min()>0
    law=np.array(shares,dtype=float)[:,None]/sum(shares)*p
    return rng.multinomial(n,law.ravel(),reps).reshape(reps,len(shares),4)


def test_case(cover,templates,counts,h,weights,cut):
    coarse,sure=profile_batch(counts,templates)
    scores=(counts*weights).sum(axis=(1,2))/counts.sum(axis=(1,2))
    outcomes=[]
    before=[]
    for c in counts:
        sizes=c.sum(axis=1)
        assert min(sizes)>0
        signed=c@PHI
        target=([S*signed//sizes[:,None],-((-S*signed)//sizes[:,None])])
        shares=list(map(int,sizes))
        baseline=classify(cover,target,shares,joint=False,polish=False)
        result=classify(cover,target,shares)
        assert baseline['label'] is None or result['label']==baseline['label']
        before.append(baseline['label'])
        outcomes.append(result)
    labels=[r['label'] for r in outcomes]
    return dict(hypothesis=h,replicates=len(labels),coarseErrors=int(np.sum(coarse!=(h==0))),
                coarseSolverUnresolved=int((~sure).sum()),scoreErrors=int(np.sum((scores>=cut)!=(h==0))),
                certifiedCorrect=labels.count(h),certifiedWrong=labels.count(1-h),unresolved=labels.count(None),
                beforeJointBound=dict(correct=before.count(h),wrong=before.count(1-h),unresolved=before.count(None)),
                unresolvedBeforeTangent=sum(v['beforeTangent'] is None for v in outcomes),
                maxDepth=max(r['depth'] for r in outcomes),maxExamined=max(r['examined'] for r in outcomes),
                firstDecision=outcomes[0])


def run():
    prev=json.loads((ROOT/'finite-budget-results.json').read_text(encoding='utf8'))
    cases=[]
    for idx,(d,n,ticks,shares,w,cut) in enumerate([
        (F('1.09'),10**7,[65,72],[206,4201],F(-105,4096),3543640358),
        (F('.866'),10**6,[72],[1],F(45,2048),1888415328),
        (F('1.105'),10**7,[66,72],[36,697],F(-43,2048),3212200850)]):
        cover=Cover(d,ticks)
        ts=np.array(ticks)*float(HT)
        pts=[(d*i/4,d*j/4) for i in range(5) for j in range(i+1)]
        templates=np.stack([full_means(p,ts) for p in pts],axis=1)
        weights=[(PHI[:,0]+float(w)*PHI[:,1])/(1+abs(float(w)))]
        if len(ticks)==2:
            weights.insert(0,-PHI[:,1])
        if idx==0:
            old=next(r['coarseFailure'] for r in prev['designs'] if r.get('coarseFailure'))
            points=[tuple(map(F,old['fields']))]
            offsets=[[[int(sign)*BOUND for sign in b] for b in old['trueBiasSigns']]]
        else:
            y=F(1715,2048) if idx==1 else F(53,128)
            points=[(d,F(0)),(d,y)]
            v=[nominal(point,h,ticks) for h,point in enumerate(points)]
            offset=[[max(-BOUND,min(BOUND,(b-a)/2)) for (a,_),(b,_) in zip(x,y)] for x,y in zip(*v)]
            offsets=[offset,[[-a for a in row] for row in offset]]
        rng=np.random.default_rng(20261221+idx)
        tests=[]
        for h,(point,bias) in enumerate(zip(points,offsets)):
            target=shifted(nominal(point,h,ticks),bias)
            pop=classify(cover,target,shares)
            assert pop['label'] in (h,None) and pop['KLInterval'][h][0]==0
            if idx==0:
                assert pop['label']==0
            means=full_means(point,ts)[h]+np.array(bias,dtype=float)
            assert np.all(target[0]-1<=S*means) and np.all(S*means<=target[1]+1)
            counts=random_counts(means,shares,n,rng,128)
            sample=test_case(cover,templates,counts,h,np.array(weights),cut/10**12)
            tests.append(dict(fields=list(map(str,point)),bias=[[str(x) for x in b] for b in bias],
                              population=pop,sample=sample))
        cases.append(dict(delta=str(d),budget=n,ticks=ticks,shares=shares,seed=20261221+idx,tests=tests,
                          independentCoverChecks=audit_cover(cover,d,ticks)))
        print(d,[(r['population']['label'],r['sample']['certifiedWrong'],r['sample']['unresolved']) for r in tests],flush=True)
    null=Cover(F('1.09'),[0],depth=1)
    test=classify(null,shifted(nominal((F(0),F(0)),0,[0]),[[F(0)]*3]),[1])
    assert test['label'] is None and all(lo==0 for lo,hi in test['KLInterval'])
    refined=[witness_search(F(v),n) for v,n in [('.8695',10**6),('.86975',10**6),('1.1155',10**7),('1.11575',10**7)]]
    sufficient=[]
    for d,n,k,w,z in [(F('.86345'),10**6,72,F(45,2048),F(0)),(F('1.09625'),10**7,66,F(-43,2048),F(-27,512))]:
        sufficient.append(risk_certificate(d,n,k,w,z))
    return dict(scale=S,objectiveScale=S*S,cases=cases,zeroTime=test,refinedAdaptiveLowerBounds=refined,
                refinedScoreCertificates=sufficient)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--verify',action='store_true')
    check_binomial_subclass()
    data=run()
    if cli.parse_args().verify:
        assert data==json.loads(OUT.read_text(encoding='utf8'))
        print('Verified population certificates, finite-shot decisions, tied hypotheses and adaptive lower bounds.')
    else:
        OUT.write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
