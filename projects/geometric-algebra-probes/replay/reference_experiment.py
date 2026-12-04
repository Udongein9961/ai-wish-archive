"""Calibrate an unknown boundary field with simultaneous leaf products. Reproduce round 19."""
import argparse
import json
from fractions import Fraction as F
from math import ceil
from pathlib import Path

from leakage_box import DEG_T, HT, SIX, T, factor, raw_node, time_moment, weights
from reference_readout import ATT, BOUND, UNIT, active, linear, nonlinear, tune_short, two_duration
from residual_experiment import model, screen
from temporal_design import OLD_LIMIT
import numpy as np


OUTPUT=Path(__file__).with_name('reference-results.json')
TICK=int(T/HT)


def full_means(fields,times):
    n,edges,g,mask=model(SIX,*fields,'both')
    system=screen.FullSpectrum(n,edges,list(map(float,g)),times)
    w=np.stack([system.weight(m)*float(alpha)
                for m,alpha in zip((mask,1<<(n-2),1<<(n-1)),ATT)],axis=1)
    half=len(w)//2
    return np.stack([np.cos(np.outer(times,system.gaps[s]))@w[s]*sign
                     for s,sign in ((slice(None,half),1),(slice(half,None),-1))])


def grid(d,n=8):
    pts=[(d*i/n,d*j/n) for i in range(n+1) for j in range(i+1)]
    return pts,np.stack([full_means(p,np.arange(TICK+1)*float(HT)) for p in pts])


def screen_scores(curves):
    result=[]
    for ref in (1,2):
        best=None
        unit=None
        for q in range(-256,257):
            values=(curves[:,:,:,0]+q/256*curves[:,:,:,ref])/(1+abs(q)/256)
            lo=values.min(axis=0)
            hi=values.max(axis=0)
            gaps=np.stack((lo[0]-hi[1],lo[1]-hi[0]))
            side,k=np.unravel_index(np.argmax(gaps),gaps.shape)
            candidate=(round(float(gaps[side,k])*UNIT),-abs(q),int(k),q,int(side))
            if best is None or candidate>best:
                best=candidate
            if q==-256:
                unit=candidate[0]
        result.append(dict(reference=ref,bestGridGapPico=best[0],tick=best[2],weight=str(F(best[3],256)),
                           plusAbove=best[4]==0,unitSubtractionBestGridGapPico=unit))
    return result


def refine(curves,screened):
    """Search multiples of 1/65536 within two coarse increments of the grid winner."""
    tick=screened['tick']
    ref=screened['reference']
    center=int(F(screened['weight'])*65536)
    best=None
    for p in range(center-512,center+513):
        s=(65536*curves[:,:,tick,0]+p*curves[:,:,tick,ref])/(65536+abs(p))
        gap=float(s[:,0].min()-s[:,1].max())
        key=(round(gap*UNIT),-abs(p),p)
        if best is None or key>best:
            best=key
    return F(best[2],65536)


def choose_two(curves):
    """Coarse search with two local refinements. The same true fields index both times."""
    joint=curves[:,:,TICK,0]
    short=curves[:,:,TICK,1]
    def gap(w,z,k):
        s=(joint+w*short+z*curves[:,:,k,1])/(1+abs(w)+abs(z))
        return float(s[:,0].min()-s[:,1].max())
    choices=((w/128,z/128,k) for k in range(4,73,4) for w in range(-12,4) for z in range(-12,13))
    best=max(choices,key=lambda args:gap(*args))
    for step in (1/512,1/2048):
        w,z,k=best
        choices=[best]+[(w+i*step,z+j*step,t) for i in range(-5,6) for j in range(-5,6)
                        for t in range(max(1,k-3),min(TICK-1,k+3)+1)]
        best=max(choices,key=lambda args:gap(*args))
    w,z,k=best
    assert k<TICK and z
    return F(w),F(z),k


def check_two(d,policy):
    w,z=(float(F(policy[k])) for k in ('lateWeight','earlyWeight'))
    t=[float(F(policy['early'])),float(T)]
    checks=0
    for a,b in [(F(0),F(1)),(F(1),F(1)),(F(213,250)/d,F(0)),(F(6,7),F(-2,3)),(F(-1),F(2,11))]:
        curves=full_means((d*a,d*b),t)
        score=(curves[:,1,0]+w*curves[:,1,1]+z*curves[:,0,1])/(1+abs(w)+abs(z))
        cut=policy['thresholdNormalizedPico']/UNIT
        assert min(score[0]-cut,cut-score[1])+1e-12>=policy['normalizedGapLowerPico']/(2*UNIT)
        checks+=2
    return checks


def sample_two(pts,curves,policy,seed):
    """Stress-test separate early resets and correlated late products at adverse grid fields."""
    w=F(policy['lateWeight'])
    z=F(policy['earlyWeight'])
    k=int(F(policy['early'])/HT)
    scores=curves[:,:,TICK,0]+float(w)*curves[:,:,TICK,1]+float(z)*curves[:,:,k,1]
    hard=[int(scores[:,0].argmin()),int(scores[:,1].argmax())]
    a=np.array([-1,-1,1,1])
    b=np.array([-1,1,-1,1])
    rng=np.random.default_rng(seed)
    copies=8192
    out=[]
    for total in (10**6,policy['shots']):
        n0=round(F(total*policy['earlyShots'],policy['shots']))
        n1=total-n0
        counts=[]
        for h,i in enumerate(hard):
            sign=2*h-1
            j,short,long=curves[i,h,TICK]
            j+=sign*float(BOUND)
            short+=sign*np.sign(float(w))*float(BOUND)
            law=(1+a*short+b*long+a*b*j)/4
            assert law.min()>0
            late=rng.multinomial(n1,law,copies)
            early=curves[i,h,k,1]+sign*np.sign(float(z))*float(BOUND)
            obs_early=2*rng.binomial(n0,(1+early)/2,copies)/n0-1
            obs_late=(late@(a*b+float(w)*a))/n1
            guess=(obs_late+float(z)*obs_early)/(1+abs(float(w))+abs(float(z)))>=policy['thresholdNormalizedPico']/UNIT
            counts.append(int(np.count_nonzero(guess!=(h==0))))
        out.append(dict(earlyShots=n0,lateShots=n1,errors=counts))
    return dict(seed=seed,replicatesPerHypothesis=copies,fields=[list(map(str,pts[i])) for i in hard],trials=out)


def point_box(fields,h,tick):
    values,err,*_=raw_node(*fields,'both',False)
    return [(F(int(x),UNIT)*a,err*a) for x,a in zip(values[h,tick],ATT)]


def trace_pair(plus,minus):
    off,mat,den,leb=weights(DEG_T)
    nodes=np.array([[abs(k+i) for i in off] for k in range(TICK)])
    vp,ep,edges,g,masks=raw_node(*plus,'both',False)
    vm,em,edgem,gm,_=raw_node(*minus,'both',False)
    upper=[]
    for j,(a,mask) in enumerate(zip(ATT,masks)):
        samples=vp[0,:,j]-vm[1,:,j]
        controls=samples[nodes].astype(object)@mat.T
        moments=time_moment(edges,g,mask)+time_moment(edgem,gm,mask)
        uncertainty=leb*(ep+em)+factor(DEG_T,HT)*moments
        upper.append(ceil(a*(F(max(abs(controls).ravel()),den)+UNIT*uncertainty)))
    dist=full_means(plus,np.linspace(0,float(T),289))[0]-full_means(minus,np.linspace(0,float(T),289))[1]
    sampled=np.max(abs(dist),axis=0)
    assert all(x*UNIT<=bound for x,bound in zip(sampled,upper))
    return dict(plus=list(map(str,plus)),minus=list(map(str,minus)),windowSupUpperPico=upper,
                sampledSupPico=np.rint(sampled*UNIT).astype(int).tolist())


def affine_witness(pts,curves,tick):
    """Find a vertex near a segment of the other class, then certify its rational convex weight."""
    x=curves[:,:,tick,:2]
    # All pairs of vertices of the other class are legitimate convex combinations.
    left,right=np.triu_indices(len(pts),1)
    best=None
    for h in (0,1):
        base=x[left,1-h]
        step=x[right,1-h]-base
        for i,v in enumerate(x[:,h]):
            diff=v-base
            for s in (-1,1):
                den=step[:,0]-s*step[:,1]
                ratios=np.divide(diff[:,0]-s*diff[:,1],den,out=np.zeros(len(den)),where=den!=0)
                mix=np.rint(np.clip(ratios,0,1)*100000).astype(int)
                dist=np.max(abs(diff-step*(mix/100000)[:,None]),axis=1)
                j=int(dist.argmin())
                item=(dist[j],h,i,int(left[j]),int(right[j]),int(mix[j]))
                if best is None or item<best:
                    best=item
    _,h,i,l,r,num=best
    p,q,s=(point_box(pts[k],hh,tick) for k,hh in ((i,h),(l,1-h),(r,1-h)))
    w=F(num,100000)
    caps=[]
    for (c,e),(d,f),(v,g) in zip(p[:2],q[:2],s[:2]):
        caps.append(ceil(UNIT*(abs(c-(1-w)*d-w*v)+e+(1-w)*f+w*g)))
    # With b_B=0, shifting each of J,A up to B changes a cell probability by at most B/2.
    minlaw=min((1+a*row[1][0]+b*row[2][0]+a*b*row[0][0]-sum(z[1] for z in row))/4
               for row in (p,q,s) for a in (-1,1) for b in (-1,1))
    assert minlaw>BOUND/2
    return dict(vertexHypothesis=['plus','minus'][h],fieldPoints=[list(map(str,pts[k])) for k in (i,l,r)],
                segmentSecondWeight=str(w),coordinateDistanceUpperPico=caps,
                minNominalOutcomeLowerPico=int(minlaw*UNIT))


def trials(pts,curves,policy,lookup,seed):
    rng=np.random.default_rng(seed)
    w=float(F(policy['weight']))
    slope=F(lookup['weight'])
    rule=lookup['classifier']
    centers=curves[:,:,TICK]
    scores=centers[:,:,0]+w*centers[:,:,1]
    # Include both extremal affine scores and both endpoints of the nearest grid pair for J,A.
    distance=np.max(abs(centers[:,None,0,:2]-centers[None,:,1,:2]),axis=-1)
    near=np.unravel_index(np.argmin(distance),distance.shape)
    a=np.array([-1,-1,1,1])
    b=np.array([-1,1,-1,1])
    copies=8192
    rows=[]
    for h,idx in sorted(set([(0,int(scores[:,0].argmin())),(1,int(scores[:,1].argmax())),
                            (0,int(near[0])),(1,int(near[1]))])):
        sign=2*h-1
        for refbias in (-1,1):
            j,short,long=centers[idx,h]+float(BOUND)*np.array([sign,refbias,0])
            law=(1+a*short+b*long+a*b*j)/4
            assert np.min(law)>0 and abs(law.sum()-1)<1e-12
            for n in sorted({10**6,rule['shots']}|({policy['shots']} if policy['shots'] else set())):
                counts=rng.multinomial(n,law,copies)
                raw_j=counts@(a*b)
                raw_a=counts@a
                # Product means are integer ratios. Bins and decisions below are far from overflow
                # in float64 but use integer products for exact membership and ties.
                ix=(raw_a.astype(object)*UNIT//(n*rule['widthPico'])-rule['firstBin']).astype(int)
                cuts=np.array(rule['thresholdsPico'])[np.clip(ix,0,len(rule['thresholdsPico'])-1)]
                statistic=slope.denominator*raw_j.astype(object)+slope.numerator*raw_a
                ds=statistic*UNIT>=cuts.astype(object)*n*(slope.denominator+abs(slope.numerator))
                affine=(raw_j+w*raw_a)/n>=policy['thresholdPico']/UNIT
                rows.append(dict(hypothesis=h,field=list(map(str,pts[idx])),referenceBiasSign=refbias,
                                 shots=n,affineErrors=int((affine!=(h==0)).sum()) if policy['shots'] else None,
                                 lookupErrors=int((ds!=(h==0)).sum())))
    return dict(seed=seed,replicates=copies,cases=rows)


def fixed_distance(plus,minus,tick):
    p=point_box(plus,0,tick)
    q=point_box(minus,1,tick)
    caps=[ceil(UNIT*(abs(x-y)+e+f)) for (x,e),(y,f) in zip(p,q)]
    return dict(time=str(tick*HT),plus=list(map(str,plus)),minus=list(map(str,minus)),
                coordinateDistanceUpperPico=caps)


def necessary_counts(pts,curves,tick,chosen=None):
    """Two admissible biased laws and an upper bound on their KL per fixed-time reset."""
    v=curves[:,:,tick]
    residual=np.maximum(0,abs(v[:,None,0]-v[None,:,1])-2*float(BOUND))
    i,k=np.unravel_index(np.sum(residual**2,axis=-1).argmin(),residual.shape[:2])
    plus,minus=(pts[i],pts[k]) if chosen is None else chosen
    p=point_box(plus,0,tick)
    q=point_box(minus,1,tick)
    shifts=[min(BOUND,max(-BOUND,(x-y)/2)) for (x,_),(y,_) in zip(p,q)]
    p=[(x-z,e) for (x,e),z in zip(p,shifts)]
    q=[(y+z,f) for (y,f),z in zip(q,shifts)]
    upper=F(0)
    for a in (-1,1):
        for b in (-1,1):
            coeff=(a*b,a,b)
            def entry(row):
                return (1+sum(k*x for k,(x,_) in zip(coeff,row)))/4,sum(e for _,e in row)/4
            x,e=entry(p)
            y,f=entry(q)
            lower=min(x-e,y-f)
            assert lower>0
            # Hessian of u log(u) is 1/u. Integrate its Taylor remainder along the chord.
            upper+=(abs(x-y)+e+f)**2/(2*lower)
    assert upper>0
    # Binary data processing at both errors <= 0.05 gives KL >= 0.9 log(19).
    log19lower=2*sum(F(9,10)**(2*j+1)/(2*j+1) for j in range(32))
    return dict(time=str(tick*HT),plus=list(map(str,plus)),minus=list(map(str,minus)),
                perShotKLUpperAtto=ceil(10**18*upper),necessaryShots=ceil(F(9,10)*log19lower/upper))


def independent_law_check():
    """Start/end X leaf bits from transition probabilities, before combining into parity."""
    fields=(F(-4,5),F(2,7))
    n,edges,g,_=model(SIX,*fields,'both')
    times=[0.,1.25,float(T)]
    sys=screen.FullSpectrum(n,edges,list(map(float,g)),times,x_basis=True)
    theory=full_means(fields,times)
    ids=np.arange(4)
    worst=0
    # Apply four independent symmetric bit errors by convolving the leaf-bit labels.
    flip=np.array([.02**i.bit_count()*.98**(2-i.bit_count()) for i in ids])
    confusion=flip[ids[:,None]^ids]
    for k,t in enumerate(times):
        table=np.zeros((2,4,4))
        for states,e,v,sign in sys.unitaries:
            u=(v*np.exp(-1j*t*e))@v.T
            labels=states>>(n-2)
            encoded=4*labels[:,None]+labels[None,:]
            block=np.bincount(encoded.ravel(),weights=(abs(u)**2).ravel(),minlength=16)
            table[int(sign<0)]+=block.reshape(4,4)/(1<<n)
        for h,raw in enumerate(table):
            observed=confusion@raw@confusion.T
            disp=ids[:,None]^ids
            a=1-2*(disp&1)
            b=1-2*(disp>>1)
            j,short,long=theory[h,k]
            analytic=(1+a*short+b*long+a*b*j)/16
            worst=max(worst,float(abs(analytic-observed).max()))
            # A final Z on leaf A permutes final X-outcome labels by xor 1.
            reversed_mean=np.sum(observed[ids^1]*(a*b))
            assert abs(reversed_mean+j)<1e-12
    assert worst<1e-12 and not any(g[-2:])
    return dict(fields=list(map(str,fields)),times=times,rawOutcomeChecks=2*len(times)*16,
                reversedParityChecks=2*len(times),maxAbsErrorFemtoCeil=ceil(worst*10**15))


def holdout(d,linear_rule,conditional):
    rng=np.random.default_rng(901)
    points=[(d*F(int(x),47),d*F(int(y),47)) for x,y in rng.integers(-47,48,(14,2))]
    points.extend([(d,0),(d,d),(-d/3,d)])
    count=0
    for fields in points:
        vals=full_means(fields,[float(T)])[:,0]
        for h,(j,a,b) in enumerate(vals):
            for dj in (-.005,.005):
                for da in (-.005,.005):
                    if linear_rule['shots']:
                        s=j+dj+float(F(linear_rule['weight']))*(a+da)
                        assert (s>=linear_rule['thresholdPico']/UNIT)==(h==0)
                    rule=conditional['classifier']
                    if rule['shots']:
                        w=float(F(conditional['weight']))
                        s=(j+dj+w*(a+da))/(1+abs(w))
                        k=int(np.floor((a+da)*UNIT/rule['widthPico']))-rule['firstBin']
                        assert 0<=k<len(rule['thresholdsPico'])
                        assert (s>=rule['thresholdsPico'][k]/UNIT)==(h==0)
                    count+=1
    return count


def compress(rule):
    """Lossless lookup-table encoding. Offset i uses the last change with index <= i."""
    cuts=rule.pop('thresholdsPico')
    idx=[0]+[i for i in range(1,len(cuts)) if cuts[i]!=cuts[i-1]]
    vals=[cuts[i] for i in idx]
    assert np.array_equal(np.repeat(vals,np.diff(idx+[len(cuts)])),cuts)
    rule.update(binCount=len(cuts),changeOffsets=idx,changeValuesPico=vals)


def run():
    rows=[]
    for d in (OLD_LIMIT,F(11,10),F(23,20),F(29,25),F(117,100),F(47,40)):
        pts,curves=grid(d)
        screened=screen_scores(curves)
        pilot=refine(curves,screened[0])
        w=tune_short(d,TICK)
        assert screened[0]['tick']==TICK and screened[0]['plusAbove']
        score=linear(d,TICK,w,1)
        cond=nonlinear(d,TICK,4,w)
        row=dict(delta=str(d),gridScreen=screened,pilotWeight=str(pilot),affine=score,
                 jointOnly=linear(d,TICK,F(0),1),conditional=cond,
                 holdoutCornerChecks=holdout(d,score,cond))
        if d in (F(117,100),F(47,40)):
            row['affineCounterexample']=affine_witness(pts,curves,TICK)
            assert max(row['affineCounterexample']['coordinateDistanceUpperPico'])<UNIT//100
        if d in (F(11,10),F(23,20),F(29,25)):
            row['necessaryFixedTime']=necessary_counts(pts,curves,TICK)
            if d in (F(23,20),F(29,25)):
                x={F(23,20):F(871,1000),F(29,25):F(431,500)}[d]
                tight=necessary_counts(pts,curves,TICK,((x,F(0)),(d,d)))
                if tight['necessaryShots']>row['necessaryFixedTime']['necessaryShots']:
                    row['necessaryFixedTime']=tight
            for s in (score,cond['classifier']):
                assert s['shots'] is None or row['necessaryFixedTime']['necessaryShots']<=s['shots']
        if d in (F(11,10),F(23,20)) and cond['classifier']['shots']:
            row['trials']=trials(pts,curves,score,cond,3061900+len(rows))
        compress(cond['classifier'])
        print(d,score['normalizedGapLowerPico'],score['shots'],cond['noiselessSamplingMarginPico'],
              cond['classifier']['shots'],flush=True)
        rows.append(row)
    assert rows[2]['affine']['shots']
    hard=trace_pair((F(121,100),F(0)),(F(121,100),F(21,64)))
    assert max(hard['windowSupUpperPico'])<UNIT//100
    fixed=fixed_distance((F(213,250),F(0)),(F(117,100),F(117,100)),TICK)
    assert max(fixed['coordinateDistanceUpperPico'])<UNIT//100
    active_tests=[]
    for d,k in ((OLD_LIMIT,TICK),(F(3,2),68)):
        for mismatch in (F(0),F(1,1000),F(2,1000),F(4,1000),F(1,100)):
            for kind in ('reversed','conserved'):
                active_tests.append(dict(delta=str(d),**active(d,k,mismatch,kind)))
    # Prior full-time controls on the same eight-spin Hamiltonian cover all present sub-boxes.
    prev=json.loads(OUTPUT.with_name('temporal-results.json').read_text(encoding='utf8'))
    controls=prev['controlCertificate']
    assert F(controls['delta'])==F(3,2) and max(controls['singleUpper']+controls['axisUpper'])<UNIT//100
    two=[]
    for d in (F(117,100),F(59,50),F(119,100),F(6,5)):
        pts,curves=grid(d)
        w,z,k=choose_two(curves)
        policy=two_duration(d,k,w,z)
        policy.update(delta=str(d),spectralClassChecks=check_two(d,policy))
        if d==F(117,100) and policy['shots']:
            policy['simulation']=sample_two(pts,curves,policy,20261203)
        two.append(policy)
        print('two durations',d,policy['normalizedGapLowerPico'],policy['shots'],flush=True)
    assert two[0]['shots']
    mismatch_upper=fixed_distance((F(3,2),F(0)),(F(3,2),F(0)),68)['coordinateDistanceUpperPico'][0]
    assert max(v['nominalGapPico'] for v in active_tests if F(v['delta'])==F(3,2))<=mismatch_upper
    return dict(shotErrorTarget='1/20',perMomentBias='1/200',gridSubdivisions=8,timeStep=str(HT),
                passive=rows,twoDurationPassive=two,wholeTraceCounterexample=hard,
                fixedTimeCounterexample=fixed,active=active_tests,
                mirrorMismatchUpperPicoAt17over8=mismatch_upper,independentLaw=independent_law_check(),
                priorControls=dict(source='temporal-results.json',delta=controls['delta'],
                                   singleUpper=controls['singleUpper'],axisUpper=controls['axisUpper']))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    data=run()
    if args.verify:
        old=json.loads(OUTPUT.read_text(encoding='utf8'))
        assert old['independentLaw']['maxAbsErrorFemtoCeil']<=1000
        old['independentLaw']['maxAbsErrorFemtoCeil']=data['independentLaw']['maxAbsErrorFemtoCeil']
        assert data==old
        print('Verified field boxes, passive and active budgets, joint laws and adversarial traces.')
    else:
        OUTPUT.write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
        print(OUTPUT.name)
