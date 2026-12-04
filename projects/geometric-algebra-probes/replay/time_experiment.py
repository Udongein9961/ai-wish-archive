"""Can an earlier passive read defeat the saved six-ring hard pair?"""
import argparse
import json
from fractions import Fraction as F
from math import ceil, comb, floor
from pathlib import Path

import numpy as np
from finite_readout import PHI, UNIT, binomial_risk, dominating_coin, normal_tail_up, risk_certificate, root_down
from finite_experiment import audit_policy
from offset_limits import exp_minus_upper, simple_laws
from reference_experiment import full_means, point_box
from time_kernel import BIAS, KDEN, KernelProof, control_curve
from time_risk import binomial_average, conditional_risk, schedule_risk


ROOT=Path(__file__).resolve().parent
OUT=ROOT/'time-choice-results.json'
CERT=ROOT/'time-kernels.npz'
DURATION=F(9,4)
N=10**6


def reconstruct(t,kernels):
    tick=min(71,floor(32*t))
    u=32*t-tick
    weights=[comb(7,k)*u**k*(1-u)**(7-k) for k in range(8)]
    return sum(w*m.astype(object) for w,m in zip(weights,kernels[tick]))/KDEN


def certify(fields,laws,saved=None):
    curves=[control_curve(f,h) for h,f in enumerate(fields)]
    proof=KernelProof(laws)
    kernels=np.zeros((72,8,4,4),dtype=np.int64) if saved is None else saved
    assert kernels.shape==(72,8,4,4) and kernels.dtype==np.int64
    worst=(-1,None,None)
    for i in range(72):
        for k in range(8):
            center=np.stack([net[i,:,k] for net,_ in curves])
            pad=np.stack([r[:,k] for _,r in curves])
            if saved is None:
                kernels[i,k],_=proof.control(center,pad)
            err=proof.error(kernels[i,k],center,pad)
            if err>worst[0]:
                worst=(err,i,k)
    assert worst[0]<=BIAS, worst
    assert np.array_equal(kernels[-1,-1],np.eye(4,dtype=np.int64)*KDEN)
    # Independent full Hamiltonian at grid points and non-grid points. Compare
    # actual propagated moments against output of each exact stochastic kernel.
    times=sorted({F(i,32) for i in range(73)}|{F(9*(2*i+1),4*82) for i in range(41)})
    ts=np.array(times,float)
    spectral=np.stack([full_means(f,ts)[h] for h,f in enumerate(fields)])
    discrepancy=0.
    for j,t in enumerate(times):
        kernel=reconstruct(t,kernels)
        assert min(kernel.flat)>=0 and all(s==1 for s in kernel.sum(axis=1))
        predicted=np.array(laws)@kernel@PHI
        discrepancy=max(discrepancy,np.max(abs(np.array(predicted,float)-spectral[:,j])))
    assert discrepancy<.005+1e-11
    return kernels,dict(controls=72*8,intervals=72,worstControlPico=worst[0],
                        worstTick=worst[1],worstIndex=worst[2],spectralTimeCount=len(ts),
                        spectralMomentChecks=6*len(ts))


def calibrated_difference(fields):
    early,late=54,72
    differences=[]
    for h,f in enumerate(fields):
        a,ea=point_box(f,h,early)[1]
        b,eb=point_box(f,h,late)[1]
        differences.append((b-a-ea-eb,b-a+ea+eb))
    gap=differences[0][0]-differences[1][1]
    cut=(differences[0][0]+differences[1][1])/2
    rows=[]
    for drift in (F(0),F('.005'),F('.006'),F('.010')):
        margin=gap/2-drift
        risk=exp_minus_upper(N*margin**2/8) if margin>0 else F(1)
        rows.append(dict(drift=str(drift),riskUpperPico=ceil(risk*UNIT)))
    # The threshold is specialized to the two fields. At zero fields, a legal
    # negative model with zero bias almost surely falls on its positive side.
    a,ea=point_box((F(0),F(0)),1,early)[1]
    b,eb=point_box((F(0),F(0)),1,late)[1]
    distance=b-a-ea-eb-cut
    assert distance>0
    wrong=1-exp_minus_upper(N*distance**2/8)
    return dict(ticks=[early,late],shots=[N//2,N//2],gapLowerPico=floor(gap*UNIT),
                threshold=str(cut),rows=rows,zeroFieldNegativeErrorLowerPico=floor(wrong*UNIT))


def binomial_checks():
    count=0
    for n in (2,9,24):
        for a in (F(2,7),F(1,2),F(37,53)):
            test=lambda k:(k*k*UNIT//(n*n),(k*k*UNIT+n*n-1)//(n*n))
            lo,hi=binomial_average(n,a,test)
            exact=UNIT*(a*a+a*(1-a)/n)
            assert lo<=exact<=hi
            count+=1
    # A non-degenerate conditional score with an exact binomial marginal.
    p=F('.500834')
    laws=[[x/2,x/2,(1-x)/2,(1-x)/2] for x in (p,1-p)]
    exact=binomial_risk(N,p,N//2,F(1,2))
    for lo,hi in conditional_risk(laws):
        assert F(lo,UNIT)<=exact[0]<=exact[1]<=F(hi,UNIT)
        count+=1
    # Independent small-N oracle: sum min(P(count),Q(count))/2 at every atom.
    laws=[[F(k,20) for k in row] for row in ((3,7,4,6),(5,4,6,5))]
    for n in (6,16):
        bayes=F(0)
        for i in range(n+1):
            for j in range(n-i+1):
                for k in range(n-i-j+1):
                    v=n-i-j-k
                    mult=comb(n,i)*comb(n-i,j)*comb(n-i-j,k)
                    bayes+=mult*min(a**i*b**j*c**k*d**v for a,b,c,d in laws)/2
        risks=conditional_risk(laws,n)
        assert sum(a for a,b in risks)<=2*UNIT*bayes<=sum(b for a,b in risks)
        count+=1
    return count


def stable_box(delta):
    # Each reset samples the early duration with probability 1/52. The score
    # at late time is (50ab+a)/51, at early time -a.
    w=F(1,50)
    rule=risk_certificate(delta,N,54,w,-w)
    cut=F(rule['thresholdPico'],UNIT)
    means=[[F(x,UNIT) for x in row] for row in rule['nominalMeanIntervalsPico']]
    def upper(drift):
        bias=(F('.005')+w*drift)/(1+2*w)
        tails=[]
        for h,((lo,hi),(vlo,vhi)) in enumerate(zip(means,rule['varianceIntervalsPico'])):
            margin=(lo-cut if h==0 else cut-hi)-bias
            assert margin>0
            z=root_down(N*margin**2/F(vhi,UNIT))
            be=F(48,100)*(1+max(abs(lo),abs(hi))+bias)/root_down(F(N*vlo,UNIT))
            tails.append(ceil(UNIT*(normal_tail_up(z)+be)))
        return tails
    data=[dict(drift=str(r),riskUpperPico=upper(r)) for r in (F(0),F('.005'),F('.006'),F('.010'))]
    lower,higher=0,10000
    while higher-lower>1:
        mid=(lower+higher)//2
        if max(upper(F(mid,10**6)))<=UNIT//20:
            lower=mid
        else:
            higher=mid
    assert max(upper(F(lower,10**6)))<=UNIT//20<max(upper(F(higher,10**6)))
    return dict(delta=str(delta),thresholdPico=rule['thresholdPico'],earlyProbability=str(F(1,52)),
                certifiedDriftMillionths=lower,driftBoundaryRiskUpperPico=upper(F(lower,10**6)),
                rows=data,nominalMeanIntervalsPico=rule['nominalMeanIntervalsPico'],
                varianceIntervalsPico=rule['varianceIntervalsPico'],spectralVarianceChecks=audit_policy(delta,rule))


def run(saved=None):
    arrays={}
    rows=[]
    for d,y in [(F('.868'),F('.856')),(F('.86816'),F('.857')),(F('.86835'),F('.858'))]:
        fields,laws,_=simple_laws(d,y)
        errors=conditional_risk(laws)
        row=dict(delta=str(d),fields=[[str(x) for x in f] for f in fields],
                 endpointLaws=[[str(x) for x in law] for law in laws],
                 oracleClassRiskPico=errors,bayesLowerPico=sum(x[0] for x in errors)//2)
        if d>F('.868'):
            key='kernel'+str(len(rows))
            kernels,cert=certify(fields,laws,None if saved is None else saved[key])
            row['timeCertificate']=cert
            arrays[key]=kernels
            assert row['bayesLowerPico']>UNIT//20
        rows.append(row)
    early=(np.array(laws)@reconstruct(F(27,16),kernels)).tolist()
    drift=[]
    for h in (0,1):
        b0,e0=point_box(fields[h],h,54)[1]
        b1,e1=point_box(fields[h],h,72)[1]
        shift=sum((p-q)*int(s) for p,q,s in zip(laws[h],early[h],PHI[:,1]))-(b1-b0)
        drift.append(ceil(UNIT*(abs(shift)+e0+e1)))
    splitRows=[]
    for count in (100000,250000,500000,N):
        bounds=schedule_risk([(count,early),(N-count,laws)])
        splitRows.append(dict(earlyShots=count,oracleClassRiskPico=bounds,
                              bayesRiskPico=[sum(x[0] for x in bounds)//2,
                                             (sum(x[1] for x in bounds)+1)//2]))
    coin=dominating_coin(*fields,levels=4)
    eps=F(coin['coinMeanUpperPico'],UNIT)
    coinRisk=binomial_risk(N,(1+eps)/2,N//2,F(1,2))
    return dict(budget=N,rows=rows,earlyTick=54,schedules=splitRows,shortDriftUpperPico=drift,
                stableBox=stable_box(d),
                stableReference=calibrated_difference(fields),binaryControl=dict(
                    epsilonUpperPico=coin['coinMeanUpperPico'],riskLowerPico=floor(coinRisk[0]*UNIT)),
                exactBinomialChecks=binomial_checks()),arrays


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--verify',action='store_true')
    if cli.parse_args().verify:
        with np.load(CERT,allow_pickle=False) as kernels:
            result,_=run(kernels)
        assert json.loads(json.dumps(result))==json.loads(OUT.read_text())
        print('Verified archived kernels, continuous-time certificates, risk bounds and controls.')
    else:
        result,arrays=run()
        np.savez_compressed(CERT,**arrays)
        OUT.write_text(json.dumps(result,indent=2)+'\n')
        print(OUT.name)
