"""Risk of continuous likelihood on the two saved delta=0.866 distributions."""
import argparse
from fractions import Fraction as F
import json
from math import comb, ceil

from continuous_experiment import nominal, ROOT
from count_risk import RANK, S, Counts, Cover, SingleTime, FocusedTime, boundary_anchors, integrate, integrate_short, quantiles
from finite_readout import binomial_risk, PHI
import numpy as np


OUT=ROOT/'count-risk-results.json'


def exact_index(n,p,u):
    acc=F(0)
    for k in range(n+1):
        acc+=comb(n,k)*p**k*(1-p)**(n-k)
        if acc>=u:
            return k
    return n


def check():
    ranks=[1,512,8192,32768,57344,65024,65535]
    num=0
    for n in (0,3,14,25):
        for p in (F(1,3),F(1,2),F(13,19)):
            for u,(lo,hi) in zip(ranks,quantiles(n,p,ranks)):
                assert lo<=exact_index(n,p,F(u,RANK))<=hi
                num+=1
    probs=[F(k,20) for k in (4,7,6,3)]
    m=[sum(p*int(s) for p,s in zip(probs,col)) for col in PHI.T]
    law=Counts(12,[(a,a) for a in m],ranks,2)
    # Direct enumeration: compare every nonempty intersection of an inverse-CDF
    # bin with its exact multinomial count atom against the reported moment box.
    from functools import lru_cache
    @lru_cache(None)
    def atoms(n,p):
        acc=F(0)
        out=[]
        for k in range(n+1):
            low=acc
            acc+=comb(n,k)*p**k*(1-p)**(n-k)
            out.append([i for i,(l,r) in enumerate(zip(ranks,ranks[1:])) if low*RANK<r and acc*RANK>l])
        return out
    checks=0
    for k,ids in enumerate(atoms(12,probs[0]+probs[3])):
        for u,js in enumerate(atoms(k,probs[3]/(probs[0]+probs[3]))):
            for v,ls in enumerate(atoms(12-k,probs[2]/(probs[1]+probs[2]))):
                vec=np.array([k-u,12-k-v,v,u])@PHI
                for i in ids:
                    for j in js:
                        for l in ls:
                            low,hi=law.target(ranks[i],ranks[i+1],j,l)
                            assert np.all(12*low<=S*vec) and np.all(S*vec<=12*hi)
                            checks+=1
    # Pure parity models: with A=L=0 data processing gives the exact profiled KL.
    from continuous_profile import BIAS
    dummy=object.__new__(SingleTime)
    a=np.array([[100000,0,0]])
    dummy.cells=[(a-BIAS,a+BIAS,a)]
    dummy.rad=np.zeros(3,dtype=int)
    for j in (-50000,80000,200000):
        m=np.array([j,0,0])
        lb,ub=dummy.bounds((m,m),0)
        q=F(S+max(50000,min(150000,j)),2*S)
        p=F(S+j,2*S)
        center=err=F(0)
        for v,w in ((p,q),(1-p,1-q)):
            z=(v-w)/(v+w)
            center+=2*v*sum(z**(2*i+1)/(2*i+1) for i in range(16))
            err+=2*v*abs(z)**33/(33*(1-z*z))
        assert int(lb[0])<=(center-err)*S*S<=(center+err)*S*S<=int(ub[0])
    return dict(inverseCDF=num,exactCountBoxChecks=checks,analyticProfileChecks=3)


def run():
    prev=json.loads((ROOT/'continuous-profile-results.json').read_text(encoding='utf8'))
    case=next(r for r in prev['cases'] if F(r['delta'])==F('.866'))
    d=F(case['delta'])
    n=case['budget']
    laws=[]
    for h,row in enumerate(case['tests']):
        fields=tuple(map(F,row['fields']))
        bias=list(map(F,row['bias'][0]))
        at=nominal(fields,h,[72])[0]
        laws.append([(v+b-e,v+b+e) for (v,e),b in zip(at,bias)])
    # A binary baseline specialized to these two specified laws, without a field-box guarantee.
    pp=(1+laws[0][0][0])/2
    pm=(1+laws[1][0][1])/2
    split=round(n*(pp+pm)/2)
    parity=[]
    for h,law in enumerate(laws):
        qs=[(1+x)/2 for x in law[0]]
        if h:
            vals=[binomial_risk(n,1-p,n-split+1) for p in qs]
        else:
            vals=[binomial_risk(n,p,split) for p in qs]
        parity.append([int(min(x[0] for x in vals)*10**12),ceil(max(x[1] for x in vals)*10**12)])
    stages=[]
    for depth,step,tol,edges in [
        (4,32,128,[1,256,2048,8192,16384,32768,49152,57344,63488,65280,65535])]:
        fit=SingleTime(Cover(d,[72],depth),boundary_anchors(d,72))
        rows=[]
        for h,law in enumerate(laws):
            coords=Counts(n,law,edges,step)
            result=integrate(coords,fit,h,tol)
            rows.append(result)
            print('depth',depth,'hypothesis',h,result,flush=True)
        stages.append(dict(fieldDepth=depth,conditionalSizeStep=step,parityRankTolerance=tol,
                           nuisanceEdges=edges,rows=rows))
    focused=FocusedTime(d,72,8)
    main=[integrate_short(law,focused,h,128,8) for h,law in enumerate(laws)]
    print('conditional short-leaf bounds',main,flush=True)
    for x,y in zip(main,stages[0]['rows']):
        assert x['lowerPico']*y['denominator']<=(y['denominator']-y['correctMass'])*10**12
        assert y['wrongMass']*10**12<=x['upperPico']*y['denominator']
    sweep=[]
    for radius in [F('.86345'),F('.869')]:
        pos=nominal((radius,F(0)),0,[72])[0]
        neg=nominal((radius,F(1715,2048)),1,[72])[0]
        shifts=[max(-F(1,200),min(F(1,200),(b-a)/2)) for (a,_),(b,_) in zip(pos,neg)]
        actual=[(a+c-e,a+c+e) for (a,e),c in zip(pos,shifts)]
        fit=SingleTime(Cover(radius,[72],6),boundary_anchors(radius,72))
        proof=integrate_short(actual,fit,0)
        sweep.append(dict(delta=str(radius),bias=list(map(str,shifts)),proof=proof))
        print('positive sweep',radius,proof,flush=True)
    assert sweep[0]['proof']['upperPico']<5*10**10<sweep[1]['proof']['lowerPico']
    return dict(delta=str(d),n=n,fields=[r['fields'] for r in case['tests']],
                bias=[r['bias'] for r in case['tests']],momentIntervals=[[[str(x),str(y)] for x,y in law] for law in laws],
                parityCut=split,parityRiskPico=parity,stages=stages,conditionalShortLeaf=main,positiveSweep=sweep,checks=check())


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--verify',action='store_true')
    verify=cli.parse_args().verify
    data=run()
    if verify:
        assert data==json.loads(OUT.read_text(encoding='utf8'))
        print('Verified exact count and quantile tests, parity risk and multinomial masses.')
    else:
        OUT.write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
