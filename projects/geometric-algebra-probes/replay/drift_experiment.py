"""Reproduce the calibration-drift bounds with both read times and one million resets."""
import argparse
from fractions import Fraction as F
import json
from math import ceil, floor
from pathlib import Path

import numpy as np
from drift_kernel import reference, required_drift, tune
from drift_score import DELTA, N, boundary, design, fixed_cut_obstruction, predict, prepare
from finite_readout import PHI, UNIT
from offset_limits import exp_minus_upper, simple_laws
from reference_experiment import full_means, point_box
from time_experiment import certify, reconstruct
from time_risk import conditional_risk, normal_risk


ROOT=Path(__file__).resolve().parent
OUT=ROOT/'drift-results.json'
CERT=ROOT/'drift-kernel.npz'


def diagonal_check(w,rule,rho):
    """Independent risk interval at the negative diagonal, including changes of bin."""
    fields=(DELTA,DELTA)
    early,ee=point_box(fields,1,54)[1]
    early-=rho/2
    moments=point_box(fields,1,72)
    biased=[(m+b,e) for (m,e),b in zip(moments,(F('.005'),rho/2,F(0)))]
    cut=F(rule['cutsPico'][0],UNIT)
    edge=F(rule['edgesPico'][1],UNIT)
    distance=edge-sum(biased[1])
    assert distance>0
    f=w/(1+2*w)
    outside=exp_minus_upper(N*(distance*(1-f))**2/2)
    probs=[(f*(1+s*early)/2,f*ee/2) for s in (-1,1)]
    probs.extend(((1-f)*(1+sum(int(a)*m for a,(m,e) in zip(row,biased)))/4,
                  (1-f)*sum(e for _,e in biased)/4) for row in PHI)
    scores=[1,-1,*[(int(row[0])+w*int(row[1]))/(1+w) for row in PHI]]
    signed=[(cut-x)*UNIT for x in scores]
    mean=sum(m*x for (m,_),x in zip(probs,signed))
    err=sum(e*abs(x) for (_,e),x in zip(probs,signed))
    lo,hi=mean-err,mean+err
    near=[max(0,lo-x,x-hi) for x in signed]
    far=[max(abs(lo-x),abs(hi-x)) for x in signed]
    vl=sum((m-e)*x*x for (m,e),x in zip(probs,near))
    vh=sum((m+e)*x*x for (m,e),x in zip(probs,far))
    rho3=sum((m+e)*x**3 for (m,e),x in zip(probs,far))
    l,r=normal_risk((floor(N*lo),ceil(N*hi),floor(N*vl),ceil(N*vh),ceil(N*rho3)),4800)
    tail=ceil(UNIT*outside)
    return dict(riskPico=[max(0,l-tail),min(UNIT,r+tail)],binExitUpperPico=tail)


def audit_score(w,rule,drift,band):
    """Full-spectrum checks of all accessible merged cuts, and a count-level replay."""
    f=float(w/(1+2*w))
    margin=rule['marginPico']/UNIT
    edges=np.array(rule['edgesPico'])/UNIT
    cuts=np.array(rule['cutsPico'])/UNIT
    rng=np.random.default_rng(25086835)
    checks=0
    replay=[]
    for point in [(DELTA,0),(DELTA,DELTA),(0,0),(F(1747,2048),)*2,(-DELTA/3,DELTA*F(4,7))]:
        physical=full_means(point,np.array([54,72])/32)
        for h in (0,1):
            early,late=physical[h]
            sign=2*h-1
            for a in (-.005,-.005+drift,0,.005-drift,.005):
                for e in (max(-.005,a-drift),min(.005,a+drift)):
                    p=(1+early[1]+e)/2
                    target=late+np.array([sign*.005,a,0])
                    late_law=(1+PHI@target)/4
                    law=np.r_[f*(1-p),f*p,(1-f)*late_law]
                    score=np.r_[1,-1,(PHI[:,0]+float(w)*PHI[:,1])/(1+float(w))]
                    mu=law@score
                    near=(edges[:-1]<=target[1]+band/UNIT)&(edges[1:]>=target[1]-band/UNIT)
                    assert max((cuts[near]-mu)*(-sign))<=-margin+1.e-11
                    checks+=1
            late_law=(1+PHI@(late+sign*np.array([.005,drift/2,0])))/4
            p=(1+early[1]-sign*drift/2)/2
            law=np.r_[f*(1-p),f*p,(1-f)*late_law]
            counts=rng.multinomial(N,law,16384)
            plus=predict(counts,w,rule)
            # Compare the integer count implementation against direct rational scoring.
            for row,answer in zip(counts[:12],plus[:12]):
                short=sum(int(x)*int(s) for x,s in zip(row[2:],PHI[:,1]))
                joint=sum(int(x)*int(s) for x,s in zip(row[2:],PHI[:,0]))
                estimate=F(short,N)*(1+2*w)/(1+w)
                value=(joint+w*short)/(N*(1+w))+F(int(row[0])-int(row[1]),N)
                idx=sum(estimate*UNIT>=z for z in rule['edgesPico'][1:-1])
                assert (value*UNIT>=rule['cutsPico'][idx])==answer
            replay.append(dict(fields=list(map(str,point)),h=h,errors=int(sum(plus!=(h==0)))))
    return dict(accessibleCutChecks=checks,countFormulaChecks=12*len(replay),
                seed=25086835,trialsPerLaw=16384,simulations=replay)


def adverse(saved=None):
    old_fields,old_laws,_=simple_laws(DELTA,F('.858'))
    fields,laws,_=simple_laws(DELTA,F(1747,2048))
    if saved is None:
        kernels,_=certify(fields,laws)
        _,k=tune(fields,laws)
        kernels[53,7]=kernels[54,0]=k
    else:
        kernels=saved
    kernels,proof=certify(fields,laws,kernels)
    early=np.array(laws)@reconstruct(F(27,16),kernels)@PHI
    centers=reference(fields,laws)
    shift=[ceil(UNIT*(abs(early[h,1]-a)+e)) for h,(a,e) in enumerate(centers)]
    error=[list(bounds) for bounds in conditional_risk(laws)]
    lower=sum(a for a,b in error)//2
    assert lower>UNIT//20 and max(shift)<9176*10**6
    return dict(negativeField=str(fields[1][0]),biasDriftUpperPico=shift,
                oldKernelDriftNecessaryPico=floor(UNIT*required_drift(old_fields,old_laws)),
                newKernelDriftNecessaryPico=floor(UNIT*required_drift(fields,laws)),
                classRisksPico=error,bayesLowerPico=lower,timeCertificate=proof),kernels


def run(saved=None):
    # A small exact scan keeps the search reproducible. The reported certificate
    # is recomputed with deeper field subdivision for the selected policy.
    scan=[]
    for w in (F(1,50),F(1,30),F(1,25),F(1,24),F(1,23),F(2,45),F(1,22)):
        p=prepare(w,3)
        r,_=boundary(w,p,5*10**9,10**9)
        scan.append([str(w),r])
    w=F(2,43)
    band=47*10**8
    width=5*10**8
    p=prepare(w,5)
    limit,rule=boundary(w,p,band,width)
    assert max(rule['riskUpperPico'])<=UNIT//20
    trial=design(w,p,(limit+1)*10**6,band,width)
    assert max(trial['riskUpperPico'])>UNIT//20
    at_eight=design(w,p,8*10**9,band,width)
    lower=fixed_cut_obstruction()
    assert max(at_eight['riskUpperPico'])<UNIT//20<lower['riskLowerPico']
    witness,kernels=adverse(saved)
    return dict(delta=str(DELTA),shots=N,ticks=[54,72],weight=str(w),bandPico=band,
                fineBinWidthPico=width,fieldDepth=5,weightScan=scan,driftMillionths=limit,
                boundaryRule=rule,at008=at_eight,fixedCut=lower,witness=witness,
                diagonalCheck=diagonal_check(w,rule,F(limit,10**6)),
                check=audit_score(w,rule,limit/10**6,band)),kernels


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--verify',action='store_true')
    if cli.parse_args().verify:
        with np.load(CERT,allow_pickle=False) as saved:
            data,_=run(saved['kernels'])
        assert data==json.loads(OUT.read_text())
        print('Verified drift bounds, count decisions, and continuous-time kernels.')
    else:
        data,kernels=run()
        np.savez_compressed(CERT,kernels=kernels)
        OUT.write_text(json.dumps(data,indent=2)+'\n')
        print(OUT.name)
