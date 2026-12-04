"""Search, certify and stress-test two-time discrimination under bounded time-dependent bias."""
import argparse
from fractions import Fraction as F
import json
from math import ceil, floor
from pathlib import Path

from leakage_box import box
from local_field_certificate import conditional_gap
from residual_experiment import model,screen
from signed_experiment import spectrum
from temporal_design import ALPHA,BOUND,HT,OLD_LIMIT,SIX,T,UNIT,design,drawup,time_rule,trace_witness
import numpy as np


OUTPUT=Path(__file__).with_name('temporal-results.json')
RATES=[F(0),F(1,1000),F(4,1000),F(6,1000),F(75,10000)]
TICKS=np.arange(73)


def spectral_grid(delta,n=16):
    times=TICKS*float(HT)
    points=[(delta*i/n,delta*j/n) for i in range(n+1) for j in range(i+1)]
    curves=np.array([spectrum(SIX,a,b,times) for a,b in points])
    return points,curves


def choose(curves,rate):
    """Brute-force time pairs on the grid. Disjoint data collection is charged in both objectives."""
    diff=curves[:,:,:,None]-curves[:,:,None,:]
    low,high=diff.min(axis=0),diff.max(axis=0)
    gap=np.maximum(low[0]-high[1],low[1]-high[0])
    dt=(TICKS[:,None]-TICKS[None,:])*float(HT)
    m=np.maximum(0,gap/2-np.minimum(.01,float(rate)*dt))
    use=(dt>0)&(m>0)
    safe=np.where(use,m,1)
    cost=24/safe**2
    cmin,cmax=curves.min(axis=0),curves.max(axis=0)
    var=1-np.maximum(np.maximum(cmin-float(BOUND),-cmax-float(BOUND)),0)**2
    for j in range(1,64):
        f=j/64
        total=np.max(var[:,:,None]/f+var[:,None,:]/(1-f),axis=0)
        cost=np.minimum(cost,6*(total+2*safe/(3*min(f,1-f)))/safe**2)
    cost[~use]=np.inf
    gap=np.where(dt>0,gap-2*np.minimum(.01,float(rate)*dt),-np.inf)
    def index(values):
        return [int(k) for k in np.unravel_index(values.argmin(),values.shape)]
    return dict(budget=index(cost),gap=index(-gap),reference=[int(cost[:,0].argmin()),0],
                passingPairs=int(use.sum()),allPairs=72*73//2)


def test_counts(schedule,points,curves,ticks,seed):
    """Simulate independent ±1 readouts at the grid's worst fields for this threshold."""
    a,b=ticks
    diff=curves[:,:,a]-curves[:,:,b]
    side=1 if schedule['plusAbove'] else -1
    indices=[(side*diff[:,0]).argmin(),(side*diff[:,1]).argmax()]
    offset=float(F(schedule['singleModelDrift']))/2
    rows=[]
    copies=32768
    rng=np.random.default_rng(seed)
    for total in (10**6,schedule['shots']):
        nl=max(1,min(total-1,round(F(total*schedule['lateShots'],schedule['shots']))))
        ne=total-nl
        errors=[]
        for h,idx in enumerate(indices):
            direction=side*(2*h-1)
            late=curves[idx,h,a]+direction*offset
            early=curves[idx,h,b]-direction*offset
            x=rng.binomial(nl,(1+late)/2,copies)
            y=rng.binomial(ne,(1+early)/2,copies)
            statistic=2*(x/nl-y/ne)
            guess_plus=side*(statistic-schedule['thresholdPico']/UNIT)>=0
            errors.append(int(np.count_nonzero(guess_plus!=(h==0))))
        rows.append(dict(total=total,lateShots=nl,earlyShots=ne,errors=errors))
    return dict(seed=seed,replicatesPerHypothesis=copies,fields=[[str(x) for x in points[i]] for i in indices],
                trials=rows)


def spectral_witness(cert):
    times=np.arange(1025)*float(T)/1024
    traces=[]
    slopes=[]
    for h,last in enumerate((0,OLD_LIMIT)):
        n,edges,g,p=model(SIX,OLD_LIMIT,last,'both')
        full=screen.FullSpectrum(n,edges,list(map(float,g)),times)
        w=full.weight(p)
        sl=slice(0,len(w)//2) if h==0 else slice(len(w)//2,None)
        w=w[sl]*float(ALPHA)*(1-2*h)
        omega=full.gaps[sl]
        traces.append(np.array([np.cos(t*omega)@w for t in times]))
        slopes.append(np.array([np.sin(t*omega)@(-omega*w) for t in times]))
    d=traces[0]-traces[1]
    speed=slopes[0]-slopes[1]
    vals=[abs(d).max(),abs(speed).max(),d[-1]]
    for v,k in zip(vals,('supPico','slopePico','atTPico')):
        lo,hi=cert[k]
        assert lo-1<=v*UNIT<=hi+1
    # Midpoint bias construction produces exactly the same Bernoulli probabilities in the proof.
    residual=float(np.max(abs((traces[0]-d/2)-(traces[1]+d/2))))
    assert residual<1e-14
    return dict(times=len(times),sampledSup=float(vals[0]),sampledSlope=float(vals[1]),midpointResidual=residual)


def changing_field_check(reference):
    """Break the near-critical threshold by changing one true field between reads, even at zero bias."""
    early,late=F(reference['early']),F(reference['late'])
    intervals=[]
    for t,last in ((early,OLD_LIMIT),(late,0)):
        n,edges,g,p=model(SIX,OLD_LIMIT,last,'both')
        count=ceil(128*t)
        values,err,_=conditional_gap(n,edges,g,[i for i,v in enumerate(g) if v],t,count,[p],
                                      False,return_models=True)
        center=int(values[0,-1,0])
        intervals.append([floor(ALPHA*(center-UNIT*err)),ceil(ALPHA*(center+UNIT*err))])
    bounds=[intervals[1][0]-intervals[0][1],intervals[1][1]-intervals[0][0]]
    assert reference['plusAbove'] and bounds[1]<reference['thresholdPico']
    return dict(times=[str(early),str(late)],trueModel='plus',earlyFields=['delta','delta'],
                lateFields=['delta','0'],delta=str(OLD_LIMIT),zeroBiasScorePico=bounds,
                thresholdPico=reference['thresholdPico'])


def holdout(rows):
    """Spectrum of signed, off-mesh rational field settings at each certified pair."""
    tests=0
    for row in rows:
        d=F(row['delta'])
        p=row['policies']['budget']
        Tpair=[float(F(p[k])) for k in ('early','late')]
        for x,y in [(F(13,21),F(-2,7)),(F(-11,13),F(9,17)),(F(1),F(7,17))]:
            means=spectrum(SIX,d*x,d*y,Tpair)
            for value,(lo,hi) in zip(means[:,1]-means[:,0],p['gapCertificate']['classPico']):
                assert lo-1<=value*UNIT<=hi+1
                tests+=1
    return tests


def run():
    for sign in (-1,1):
        assert drawup([[0,sign]],1,1/(4*T),F(0))==[UNIT//2,UNIT//2]
    assert drawup([[0,1,1],[1,1,0]],1,F(0),F(0))==[UNIT,UNIT]
    for t in (F(0),HT/3,T-HT/7):
        w,_=time_rule(t)
        for k in (0,2,4,6):
            assert sum(v*(j*HT)**k for j,v in w.items())==t**k
    tight=F(766,100000)
    critical_high=F(7667,1000000)
    witness=trace_witness(OLD_LIMIT,rates=RATES+[tight,critical_high])
    assert witness['supPico'][1]<UNIT//100 and witness['rates'][-1]['impossible']
    rows=[]; simulations=[]
    for d,rates in [(OLD_LIMIT,RATES),(F(3,2),[F(0),F(1,1000),F(2,1000)])]:
        points,curves=spectral_grid(d)
        for r in rates:
            choice=choose(curves,r)
            policies={}
            for name in ('budget','gap','reference'):
                ticks=choice[name]
                if ticks[0]==ticks[1]:
                    policies[name]=None  # no passing reference in this screen
                    continue
                late,early=(k*HT for k in ticks)
                p=design(d,late,early,r)
                plus,minus=p['gapCertificate']['classPico']
                diff=curves[:,:,ticks[0]]-curves[:,:,ticks[1]]
                for col,bounds in zip(diff.T,[plus,minus]):
                    assert col.min()*UNIT>=bounds[0]-1 and col.max()*UNIT<=bounds[1]+1
                policies[name]=p
            assert policies['budget']['shots']
            hard=next((v for v in witness['rates'] if F(v['rate'])==r),None)
            if hard is not None:
                for policy in policies.values():
                    if policy is not None and policy['shots'] is not None:
                        assert hard['necessaryShots']<=policy['shots']
                        assert policy['postDriftSeparationPico']<=hard['excessPico'][1]
            rows.append(dict(delta=str(d),rate=str(r),screen=choice,policies=policies))
            if (d==OLD_LIMIT and r==0) or (d==F(3,2) and r==F(1,1000)):
                simulations.append(test_counts(policies['budget'],points,curves,choice['budget'],20261203+len(simulations)))
    # Refine around the sampled maximum of the adverse pair's slope.
    close=[]
    for s,t in [(F(270,128),F(271,128)),(F(541,256),F(542,256)),
                (F(1081,512),F(1085,512)),(F(2163,1024),F(2169,1024))]:
        policy=design(OLD_LIMIT,t,s,tight,13)
        up,down=policy['gapCertificate']['classPico']
        threshold=policy['thresholdPico']
        limit=F(min(up[0]-threshold,threshold-down[1]),UNIT)/(t-s)
        close.append(dict(policy=policy,sufficientRateExclusive=str(limit)))
    lower=max(F(v['sufficientRateExclusive']) for v in close)
    upper=F(witness['slopePico'][1],2*UNIT)
    assert tight<lower<=upper<critical_high
    # The same four all-time controls apply to every smaller field box by inclusion.
    controls=box(F(3,2),F(1,8),11)
    assert max(controls['singleUpper']+controls['axisUpper'])<UNIT//100
    return dict(witness=witness,spectralAudit=spectral_witness(witness),schedules=rows,
                fieldGridSubdivisions=16,refined=close,criticalRate=[str(lower),str(upper)],
                controlCertificate=controls,binomial=simulations,changingFields=changing_field_check(close[0]['policy']),
                holdoutClassChecks=holdout(rows))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    data=run()
    if args.verify:
        old=json.loads(OUTPUT.read_text(encoding='utf8'))
        aud,ref=data.pop('spectralAudit'),old.pop('spectralAudit')
        assert all(abs(aud[k]-ref[k])<1e-12 for k in aud)
        assert data==old
        print('Verified whole traces, Lipschitz bounds, parameter coverage, shot allocations and binomial trials.')
    else:
        OUTPUT.write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
        print(OUTPUT.name)
