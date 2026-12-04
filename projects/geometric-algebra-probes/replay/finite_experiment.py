"""Fixed-budget design, multinomial fitting, and full-window lower bounds. Run with --verify to replay."""
import argparse
from fractions import Fraction as F
import json
from itertools import product
from math import ceil, comb
from pathlib import Path

from finite_readout import PHI, LAST, HT, UNIT, BOUND, binomial_risk, dominating_coin, risk_certificate
from reference_experiment import full_means, grid, independent_law_check
import numpy as np


OUT=Path(__file__).with_name('finite-budget-results.json')


def choose(curves):
    """Screen a two-duration categorical score by margin per standard deviation."""
    J,A,L=np.moveaxis(curves[:,:,LAST],-1,0)
    def quality(w,z,l,k):
        s=J+w*A+l*L+z*curves[:,:,k,1]
        norm=1+abs(w)+abs(z)+abs(l)
        gap=(s[:,0].min()-s[:,1].max())/2-float(BOUND)*norm
        # Randomizing the early duration makes the per-reset score iid.
        e2=norm*((1+w*w+l*l+2*w*L+2*l*A+2*w*l*J)/(1+abs(w)+abs(l))+abs(z))
        return gap/np.sqrt(e2.max())
    best=(0.,0.,0.,LAST)
    for k in range(4,LAST+1,4):
        for w in (0.,-.03125,-.0625,.03125):
            for z in np.arange(-20,21)/128:
                trial=(w,z,0.,k)
                if quality(*trial)>quality(*best):
                    best=trial
    for scale,time_width in ((1/256,4),(1/1024,2),(1/4096,1)):
        w,z,l,k=best
        options=[(w+i*scale,z+j*scale,l,t) for i in range(-6,7) for j in range(-8,9)
                 for t in range(max(1,k-time_width),min(LAST,k+time_width)+1)]
        best=max([best]+options,key=lambda a:quality(*a))
        w,z,l,k=best
        best=max([(w,z,l+i*scale,k) for i in range(-4,5)],key=lambda a:quality(*a))
    w,z,l,k=best
    if k==LAST:
        w,z=w+z,0.
    return int(k),F(w),F(z),F(l)


def witness_search(d,n):
    ts=np.arange(LAST+1)*float(HT)
    p=full_means((d,0),ts)[0]
    def quality(y):
        q=full_means((d,y),ts)[1]
        m=(p+q)/2
        diff=(p-q)/2
        u=np.clip(np.zeros_like(diff),diff-.005,diff+.005)
        for j,k in [(1,2),(2,1)]:
            u[:,j]=np.clip(u[:,0]*(m[:,k]-m[:,0]*m[:,j])/(1-m[:,0]**2),diff[:,j]-.005,diff[:,j]+.005)
        return np.max(abs(u@PHI.T)/(1+m@PHI.T))
    candidates={F(j,32) for j in range(int(d*32)+1)}|{d}
    y=min(sorted(candidates),key=quality)
    for step in (F(1,256),F(1,2048)):
        y=min([y+i*step for i in range(-8,9) if 0<=y+i*step<=d],key=quality)
    cert=dominating_coin((d,F(0)),(d,y),4)
    eps=F(cert['coinMeanUpperPico'],UNIT)
    risk=binomial_risk(n,(1+eps)/2,n//2,F(1,2))
    return dict(cert,budget=n,delta=str(d),minimaxErrorLowerPico=int(UNIT*risk[0]))


def parity_obstruction(n,d):
    cert=dominating_coin((d,F(0)),(d,d),4,parity_only=True)
    eps=F(cert['coinMeanUpperPico'],UNIT)
    risk=binomial_risk(n,(1+eps)/2,n//2,F(1,2))
    return dict(cert,budget=n,delta=str(d),minimaxErrorLowerPico=int(UNIT*risk[0]))


def reference_checks():
    checks=0
    for n in range(1,19):
        for p in (F(1,7),F(1,2),F(11,13)):
            probs=[comb(n,k)*p**k*(1-p)**(n-k) for k in range(n+1)]
            for c in (0,n//2,n):
                for tie in (F(0),F(1,2)):
                    lo,hi=binomial_risk(n,p,c,tie)
                    assert lo<=sum(probs[:c])+tie*probs[c]<=hi
                    checks+=1
    for n,p in [(1024,F(37,64)),(4096,F(1,2))]:
        c=int(n*p)
        a,b=p.numerator,p.denominator-p.numerator
        term=b**n
        partial=0
        for k in range(c):
            partial+=term
            term=term*(n-k)*a//((k+1)*b)
        exact=F(2*partial+term,2*p.denominator**n)
        lo,hi=binomial_risk(n,p,c,F(1,2))
        assert lo<=exact<=hi and hi-lo<F(1,10**16)
        checks+=1
    # Explicit reconstruction of a four-outcome experiment from a dominating binary channel.
    p=[F(x,100) for x in (24,27,26,23)]
    q=[F(x,100) for x in (25,25,25,25)]
    eps=max(abs(a-b)/(a+b) for a,b in zip(p,q))
    kernels=[[(a+b)/2+s*(a-b)/(2*eps) for a,b in zip(p,q)] for s in (1,-1)]
    assert all(min(row)>=0 and sum(row)==1 for row in kernels)
    for sign,expected in [(1,p),(-1,q)]:
        measured=[((1+sign*eps)*a+(1-sign*eps)*b)/2 for a,b in zip(*kernels)]
        assert measured==expected
    return checks


def audit_policy(d,rule):
    k=rule['earlyTick']
    f=float(F(rule['conditionalEarlyProbability']))
    w,z,l=(float(F(rule[key])) for key in ('lateShort','earlyShort','lateLong'))
    scores=np.array([np.sign(z)*PHI[:,1],(PHI@np.array([1,w,l]))/(1+abs(w)+abs(l))])
    ts=np.array([k,LAST])*float(HT)
    count=0
    for x,y in [(0,0),(-d,d),(0,d),(d*F(13,17),-d*F(4,7)),(-d*F(5,11),d*F(23,29))]:
        vals=full_means((x,y),ts)
        for h,v in enumerate(vals):
            base=(1+v@PHI.T)/4
            prob=np.array([f,1-f])[:,None]
            mu=(base*prob*scores).sum()
            a,b=rule['nominalMeanIntervalsPico'][h]
            assert a-1<=mu*UNIT<=b+1
            a,b=rule['varianceIntervalsPico'][h]
            for signs in product((-1,1),repeat=6):
                law=(1+(v+.005*np.reshape(signs,(2,3)))@PHI.T)/4
                assert law.min()>0
                mean=(law*prob*scores).sum()
                var=(law*prob*(scores-mean)**2).sum()
                assert a-1<=var*UNIT<=b+1
                count+=1
    return count


def profile_batch(counts,templates):
    """Profile multinomial log likelihood over each grid field's moment-offset box.

    A tangent to the convex deviance bounds its minimum from below. Both class extrema
    are checked, so the fitted *grid* label can be audited without relying on convergence speed.
    """
    reps,nt,_=counts.shape
    # templates shape: two hypotheses, field points, times, three nominal means
    fields=templates.shape[1]
    model=templates.reshape(1,2*fields,nt,3)
    lower,upper=model-.005,model+.005
    assert (1+model@PHI.T).min()>.015
    total=counts.sum(axis=-1)[:,None,:,None]
    freq=counts[:,None]/np.maximum(1,total)
    moment=np.clip(freq@PHI,lower,upper)
    for sweep in range(14):
        for j,sign in enumerate(PHI.T):
            v=1+moment@PHI.T
            grad=-(freq*sign/v).sum(axis=-1)
            hess_cap=(freq/(v-.01)**2).sum(axis=-1)
            moment[:,:,:,j]=np.clip(moment[:,:,:,j]-grad/np.maximum(1e-15,hess_cap),lower[:,:,:,j],upper[:,:,:,j])
        if sweep not in (1,4,8,13):
            continue
        v=1+moment@PHI.T
        gradient=-(freq/v)@PHI
        step=np.where(gradient>=0,lower-moment,upper-moment)
        # Roundoff padding is for numerical auditing of fit labels; risk certificates use rational bounds.
        loss=(total*freq*np.log(np.maximum(freq,1e-300)*4/v)).sum(axis=(2,3))
        dual=loss+(total*(gradient*step)).sum(axis=(2,3))
        high=loss.reshape(reps,2,fields).min(axis=2)+1e-6
        low=dual.reshape(reps,2,fields).min(axis=2)-1e-6
        certain=(high[:,0]<low[:,1])|(high[:,1]<low[:,0])
        if certain.all():
            break
    return high[:,0]<=high[:,1],certain


def sample(d,row,nfit,seed,reps=768):
    k=row['earlyTick']
    f=float(F(row['conditionalEarlyProbability']))
    w,z,l=(float(F(row[key])) for key in ('lateShort','earlyShort','lateLong'))
    ticks=[k,LAST] if f else [LAST]
    ts=np.array(ticks)*float(HT)
    def training(mesh):
        pts=[(d*i/mesh,d*j/mesh) for i in range(mesh+1) for j in range(i+1)]
        return np.swapaxes(np.array([full_means(p,ts) for p in pts]),0,1)
    dense=training(nfit)
    ids=[i*(i+1)//2+j for i in range(0,nfit+1,3) for j in range(0,i+1,3)]
    coarse=dense[:,ids]
    cut=row['thresholdPico']/UNIT
    band=row['overrideBandPico']/UNIT
    n=row['budget']
    rng=np.random.default_rng(seed)
    out=[]
    for h in range(2):
        for test,(x,y) in enumerate([(d,F(0)),(d,d),(d,d*F(47,61)),(d*F(41,49),d*F(5,37))]):
            sign=2*h-1
            vals=full_means((x,y),ts)[h]
            # Four-outcome laws at adverse signs of the score's moment biases.
            drift=np.array([[0,np.sign(z),0],[1,np.sign(w),np.sign(l)]]) if f else np.array([[1,np.sign(w),np.sign(l)]])
            bias=(np.where(drift==0,(-1)**test,drift))*sign*float(BOUND)
            laws=(1+(vals+bias)@PHI.T)/4
            assert laws.min()>0
            ps=laws*np.array([f,1-f] if f else [1])[:,None]
            counts=rng.multinomial(n,ps.ravel(),reps).reshape(reps,len(ts),4)
            late_score=(PHI@np.array([1,w,l]))/(1+abs(w)+abs(l))
            score=counts[:,-1]@late_score
            if f:
                score+=counts[:,0]@(np.sign(z)*PHI[:,1])
            score/=n
            aff=score>=cut
            fits=[]
            for candidates in (coarse,dense):
                pieces=[profile_batch(counts[i:i+16],candidates) for i in range(0,reps,16)]
                labels=np.concatenate([a for a,_ in pieces])
                sure=np.concatenate([a for _,a in pieces])
                fits.append((labels,sure))
            picked=np.where((abs(score-cut)<=band)&fits[1][1],fits[1][0],aff)
            errors=lambda a:int(np.count_nonzero(a!=(h==0)))
            out.append(dict(hypothesis=h,fields=[str(x),str(y)],offMesh=test>=2,affineErrors=errors(aff),
                            coarseFitErrors=errors(fits[0][0]),denseFitErrors=errors(fits[1][0]),
                            bandFitErrors=errors(picked),overrides=int(np.count_nonzero(picked!=aff)),
                            uncertainFitLabels=[int((~s).sum()) for _,s in fits]))
    return dict(seed=seed,replicates=reps,mesh=[nfit//3,nfit],cases=out)


def coarse_failure(d,row):
    """Find a wrong limiting profile decision and certify a gap using two KL inequalities."""
    from reference_experiment import point_box
    f=F(row['conditionalEarlyProbability'])
    ticks=[row['earlyTick'],LAST]
    assert 0<f<1
    ts=np.array(ticks)*float(HT)
    mesh=[(d*i/4,d*j/4) for i in range(5) for j in range(i+1)]
    grid_means=np.array([full_means(p,ts) for p in mesh])
    rng=np.random.default_rng(827)
    for i in range(150):
        x,y=sorted(rng.integers(0,int(d*64)+1,2),reverse=True)
        fields=(F(int(x),64),F(int(y),64))
        values=full_means(fields,ts)
        for h in (0,1):
            bias=rng.choice([-1,1],size=(2,3))
            true=values[h]+bias*.005
            # Pinsker, with either bounded moment as a test function.
            lower=(np.maximum(0,abs(grid_means[:,h]-true)-.005).max(axis=-1)**2)@np.array([float(f),1-float(f)])/2
            wrong=np.clip(true,grid_means[:,1-h]-.005,grid_means[:,1-h]+.005)
            p=(1+true@PHI.T)/4
            q=(1+wrong@PHI.T)/4
            upper=(((p-q)**2/(2*np.minimum(p,q))).sum(axis=-1))@np.array([float(f),1-float(f)])
            j=int(upper.argmin())
            if upper[j]*1.01+1e-9>=lower.min():
                continue
            at=[[ (v+int(s)*BOUND,r) for (v,r),s in zip(point_box(fields,h,t),b)] for t,b in zip(ticks,bias)]
            mins=[]
            for candidate in mesh:
                cost=F(0)
                for t,part,share in zip(ticks,at,(f,1-f)):
                    other=point_box(candidate,h,t)
                    distance=max(max(0,abs(v-w)-r-s-BOUND) for (v,r),(w,s) in zip(part,other))
                    cost+=share*distance**2/2
                mins.append(cost)
            cost=F(0)
            offsets=[]
            for t,part,share in zip(ticks,at,(f,1-f)):
                other=point_box(mesh[j],1-h,t)
                shift=[max(-BOUND,min(BOUND,v-w)) for (v,_),(w,_) in zip(part,other)]
                offsets.append(list(map(str,shift)))
                for sign in PHI:
                    pc=(1+sum(int(a)*v for a,(v,_) in zip(sign,part)))/4
                    qc=(1+sum(int(a)*(w+b) for a,(w,_),b in zip(sign,other,shift)))/4
                    pr=sum(r for _,r in part)/4
                    qr=sum(r for _,r in other)/4
                    prob=min(pc-pr,qc-qr)
                    assert prob>0
                    cost+=share*(abs(pc-qc)+pr+qr)**2/(2*prob)
            if cost<min(mins):
                return dict(delta=str(d),ticks=ticks,earlyProbability=str(f),hypothesis=h,fields=list(map(str,fields)),
                            trueBiasSigns=bias.tolist(),oppositeGridPoint=list(map(str,mesh[j])),oppositeOffsets=offsets,
                            correctClassKLAtLeastAtto=int(10**18*min(mins)),wrongClassKLAtMostAtto=ceil(10**18*cost),
                            meshSubdivisions=4,examinedFieldCount=i+1)
    return None


def run():
    tests=reference_checks()
    catalog=[]
    for n,values in [(10**6,['.85','.86','.8618','.863','.8634','.865','.868']),
                     (10**7,['.97','.975','1.09','1.095','1.096','1.098','1.10'])]:
        for val in values:
            d=F(val)
            _,curves=grid(d)
            k,w,z,l=choose(curves)
            parity=risk_certificate(d,n,LAST,F(0),F(0))
            categorical=risk_certificate(d,n,k,w,z,l)
            # Reserve a small interval of the decision boundary for a complete histogram fit.
            chosen=None
            for band in [F(1,10000),F(1,20000),F(1,50000),F(1,100000),F(1,500000),F(0)]:
                rule=risk_certificate(d,n,k,w,z,l,band)
                if max(rule['categoricalErrorUpperPico'])<=UNIT//20:
                    chosen=rule
                    break
            row=dict(delta=str(d),budget=n,parity=parity,score=categorical,guarded=chosen,
                     spectrumVarianceChecks=audit_policy(d,categorical))
            if val in ('.86','1.09') and chosen:
                row['fits']=sample(d,chosen,12,20261203+n,512)
                if val=='1.09':
                    row['coarseFailure']=coarse_failure(d,chosen)
            print('design',val,n,parity['routedErrorUpperPico'],categorical['categoricalErrorUpperPico'],
                  chosen and chosen['overrideBandPico'],flush=True)
            catalog.append(row)
    hard=[]
    for n,values in [(10**6,['.869','.87']),(10**7,['1.115','1.116','1.1175','1.12'])]:
        for d in map(F,values):
            cert=witness_search(d,n)
            hard.append(cert)
            print('obstruction',d,cert['minimaxErrorLowerPico'],flush=True)
    brackets=[]
    for n in (10**6,10**7):
        rows=[r for r in catalog if r['budget']==n]
        lower=max(F(r['delta']) for r in rows if min(max(r['score']['categoricalErrorUpperPico']),
                  max(r['score']['routedErrorUpperPico']),max(r['parity']['routedErrorUpperPico']))<=UNIT//20)
        upper=min(F(r['delta']) for r in hard if r['budget']==n and r['minimaxErrorLowerPico']>UNIT//20)
        assert lower<upper
        brackets.append(dict(budget=n,sufficient=str(lower),impossible=str(upper)))
    parity=[parity_obstruction(n,d) for n,d in ((10**6,F('.863')),(10**7,F('.975')))]
    assert all(r['minimaxErrorLowerPico']>UNIT//20 for r in parity)
    return dict(designs=catalog,hardPairs=hard,parityOnlyHardPairs=parity,brackets=brackets,exactBinomialChecks=tests,
                lawChecks=independent_law_check())


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    data=run()
    if args.verify:
        old=json.loads(OUT.read_text(encoding='utf8'))
        assert old['lawChecks']['maxAbsErrorFemtoCeil']<1000
        old['lawChecks']['maxAbsErrorFemtoCeil']=data['lawChecks']['maxAbsErrorFemtoCeil']
        assert old==data
        print('Verified fixed-budget risks, adaptive lower bounds, multinomial fits and binomial reference sums.')
    else:
        OUT.write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
        print(OUT.name,data['brackets'])
