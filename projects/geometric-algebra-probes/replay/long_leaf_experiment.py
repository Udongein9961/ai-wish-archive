"""Round 27: replay the long-leaf repair, its obstruction, and full-count oracle bounds."""
import argparse
import json
from fractions import Fraction as F
from math import ceil,floor,lcm
from pathlib import Path

import numpy as np

from finite_readout import PHI,UNIT,binomial_risk
from long_leaf_oracle import bayes_interval,odds_band,oracle,search
from long_leaf_score import B,CUT,DELTA,KNOT,N,RHO,ROUTE,W,local_risk,obstruction,scores
from reference_experiment import full_means,point_box


OUT = Path(__file__).with_name('long-leaf-results.json')


def predict(counts,gamma):
    """Released hinge with the added late long mean, on the same six counts."""
    x = np.asarray(counts)
    if x.ndim==0 or x.shape[-1]!=6 or x.dtype.kind not in 'iu' or (x<0).any() or (x>N).any():
        raise ValueError('expected six nonnegative integer counts')
    x = x.astype(np.int64)
    if (x.sum(axis=-1)!=N).any():
        raise ValueError('expected one million resets')
    results = []
    for slope in (F(0),F('.052')):
        coeff = scores(gamma)
        for i,sign in enumerate(PHI[:,1],2):
            coeff[i] -= int(sign)*slope/(1-ROUTE)
        den = lcm(*(a.denominator for a in coeff))
        weights = np.array([int(a*den) for a in coeff],dtype=np.int64)
        assert int(abs(weights).max())*N<2**62
        results.append(x@weights>=ceil((CUT-slope*KNOT)*den*N))
    return results[0]&results[1]


def replay():
    from hinge_readout import predict as old
    rng = np.random.default_rng(27008800)
    rows = []
    gamma = F('-.002')
    for h,fields in enumerate(((DELTA,0),(DELTA,DELTA))):
        m = full_means(fields,np.array([54,72])/32)[h]
        s = 2*h-1
        e = m[0,1]-s*float(RHO)/2
        late = m[1]+s*np.array([float(B),float(RHO)/2,0])
        f = float(ROUTE)
        law = np.r_[f*(1-e)/2,f*(1+e)/2,(1-f)*(1+PHI@late)/4]
        counts = rng.multinomial(N,law,size=65536)
        before,after = predict(counts,0),predict(counts,gamma)
        assert np.array_equal(before,old(counts,W,F(0),F('.052'),KNOT,int(CUT*UNIT),ROUTE))
        for row,result in zip(counts[:32],after[:32]):
            v = F(int(row[2:]@PHI[:,1]),N)/(1-ROUTE)
            raw = sum(int(n)*a for n,a in zip(row,scores(gamma)))/N
            assert (raw>=CUT+F('.052')*max(0,v-KNOT))==result
        rows.append(dict(h=h,oldErrors=int(sum(before!=(h==0))),newErrors=int(sum(after!=(h==0))),
                         different=int(sum(before!=after)),
                         oldRiskPico=local_risk(h,0,0),newRiskPico=local_risk(h,gamma,0)))
    return dict(seed=27008800,trialsPerLaw=65536,weight=str(gamma),rows=rows)


def break_odds(witness):
    p,q = [[F(s) for s in row] for row in witness['late']]
    changed = [x+F(int(b),4000) for x,b in zip(q,PHI[:,2])]
    field = F(witness['negativeField'])
    m,err = point_box((field,field),1,72)[2]
    assert abs(sum(x*int(b) for x,b in zip(changed,PHI[:,2]))-m)+err<=B
    assert sum(changed)==1 and min(changed)>0
    assert all(sum((x-y)*int(s) for x,y,s in zip(changed,q,col))==0 for col in PHI[:,:2].T)
    ratio = (p[3]*p[1]*changed[0]*changed[2])/(p[0]*p[2]*changed[3]*changed[1])
    assert ratio!=1
    return dict(negativeLongChange='1/1000',twoRecordLikelihoodRatioQuotient=str(ratio))


def run():
    whole = odds_band()
    pair = oracle(RHO,F('.8541'),F('.00032'))
    universal = oracle(F('.00895'),F(2669,3125),F(83,250000))
    assert pair['routed']['riskPico'][1]<UNIT//20<universal['allSchedules']['riskPico'][0]
    p = F('.5008225')
    low,high = binomial_risk(N,p,N//2,F(1,2))
    reference = [floor(UNIT*low),ceil(UNIT*high)]
    check = bayes_interval([[[p,1-p],[1-p,p]]])['riskPico']
    assert check[0]<=reference[0]<=reference[1]<=check[1]
    sample = replay()
    assert sample['rows'][1]['newRiskPico'][1]<UNIT//20<sample['rows'][0]['newRiskPico'][0]
    return dict(shots=N,delta=str(DELTA),ticks=[54,72],route=str(ROUTE),drift=str(RHO),
                fixedScoreObstruction=obstruction(),replay=sample,commonOdds=whole,
                sameOddsPairAt8800=pair,allPredeterminedSchedulesAt8950=universal,
                unequalOddsExample=break_odds(pair),
                binomialAudit=dict(p=str(p),exactPico=reference,tiltedPico=check))


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--verify',action='store_true')
    cli.add_argument('--search',action='store_true')
    args = cli.parse_args()
    if args.search:
        for r,(_,v,a) in search(list(map(F,['.00894','.00895','.00896']))).items():
            print(str(r),str(v),str(a),oracle(r,v,a)['allSchedules']['riskPico'])
    else:
        result = run()
        if args.verify:
            assert result==json.loads(OUT.read_text())
            print('Verified long-leaf obstruction, full field box, likelihood bounds and count replay.')
        else:
            OUT.write_text(json.dumps(result,indent=2)+'\n')
            print(OUT.name)
