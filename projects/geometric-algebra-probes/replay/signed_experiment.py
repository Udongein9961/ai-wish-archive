"""Signed boundary susceptibilities, independent whole-ring audits and calibration boxes."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import json
from math import ceil, factorial, floor, lcm
from pathlib import Path
from statistics import median
from time import perf_counter_ns

from residual_experiment import T,arc,full_node,model,screen
from local_field_certificate import conditional_gap,envelope,moments24
from residual_arc import ALPHA,UNIT,certify,leaf_protocol,radius_curve,tolerated,trajectory
from signed_arc import boundary_moments,coefficients,controls,cubature,remainder_curve,rule
import numpy as np


DATA=Path(__file__).with_name('signed-arc-results.json')


def pauli_reference(arcs,t,tol=F(1,10**9)):
    """[e_i²] from full Pauli moments, with a uniform time-Taylor remainder."""
    width,edges,g,probe=model(arcs,0,0,'both')
    den=lcm(*(F(v).denominator for v in [*g,*(w for _,_,w in edges)]))
    mass=sum(abs(w) for _,_,w in edges)+sum(map(abs,g))
    depth=2
    def tail(d):
        return 2*ALPHA*t**2*(2*mass*t)**(d-1)/factorial(d-1)
    while 2*tail(depth)>tol:
        depth+=2
    radius=tail(depth)
    results={'positive':[],'negative':[],'terms':[]}
    for site in (0,len(arcs[0][0])):
        centers=[]
        for sign,key in ((1,'positive'),(-1,'negative')):
            terms=[((1<<a)|(1<<b),0,int(w*den)*(sign if j==0 else 1),0)
                   for j,(a,b,w) in enumerate(edges) if w]
            terms.extend((0,1<<j,int(v*den),0) for j,v in enumerate(g) if v)
            terms.append((0,1<<site,den,1))
            @lru_cache(None)
            def moves(label):
                z,x=divmod(label,1<<width)
                return [(label^(u<<width)^v,degree,2*(right-left)*w)
                        for u,v,w,degree in terms
                        for left,right in [((u&x).bit_count()%2,(v&z).bit_count()%2)]
                        if left!=right]
            state=[{probe:1},{},{}]
            center=F(0)
            weight=ALPHA
            for j in range(1,depth//2+1):
                nxt=[defaultdict(int) for _ in state]
                for k,part in enumerate(state):
                    for label,amplitude in part.items():
                        for dest,degree,v in moves(label):
                            if degree+k<=2:
                                nxt[degree+k][dest]+=amplitude*v
                state=[{k:v for k,v in part.items() if v} for part in nxt]
                mu=sum(v*v for v in state[1].values())+2*sum(v*state[2].get(k,0) for k,v in state[0].items())
                weight*=-t*t/(den*den*(2*j)*(2*j-1))
                center+=weight*mu
            moves.cache_clear()
            centers.append(center)
            results[key].append([floor(UNIT*(center-radius)),ceil(UNIT*(center+radius))])
        gap=centers[0]-centers[1]
        results['terms'].append([floor(UNIT*(gap-2*radius)),ceil(UNIT*(gap+2*radius))])
    return dict(**results,degree=depth)


def spectrum(arcs,e0,e1,times):
    n,edges,fields,p=model(arcs,e0,e1,'both')
    full=screen.FullSpectrum(n,[(a,b,float(w)) for a,b,w in edges],list(map(float,fields)),np.array(times))
    weights=full.weight(p)
    # Two spin-flip sectors per hypothesis. FullSpectrum embeds the flux sign in the weights.
    split=len(weights)//2
    values=[]
    for sl,sign in [(slice(0,split),1),(slice(split,None),-1)]:
        w=weights[sl]*float(ALPHA)*sign
        values.append(np.array([np.cos(t*full.gaps[sl]) @ w for t in times]))
    return np.array(values)


def compare(reference,test,contained=True):
    for key in ('positive','negative','terms'):
        for (a,b),(lo,hi) in zip(reference[key],test[key]):
            assert (lo<=a<=b<=hi if contained else max(a,lo)<=min(b,hi)),(key,a,b,lo,hi)


def oriented(pair,sign):
    return pair if sign==1 else (-pair[1],-pair[0])


def box_report(arcs,horizon,tick,coeff,*,single_quartics=None):
    count=128
    assert F(horizon)*tick/count==F(coeff['time'])
    settings=leaf_protocol(arcs,horizon,count)
    on=settings['both']
    cap=controls(arcs,horizon,count,settings)
    q4=remainder_curve(arcs,horizon,count,4,'both')[tick]
    side=1 if on['plusAbove'][tick] else -1
    # All quantities in trillionths. Orient up so the + model is always above.
    gap=on['lower'][tick]
    mid=side*on['midpoint'][tick]
    miderr=on['midpointError']
    pos=sum(min(0,oriented(pair,side)[0]) for pair in coeff['positive'])
    neg=sum(max(0,oriented(pair,side)[1]) for pair in coeff['negative'])
    abspos=sum(max(map(abs,pair)) for pair in coeff['positive'])
    absneg=sum(max(map(abs,pair)) for pair in coeff['negative'])
    def judge(eps,mode):
        u=eps**2
        loss=on['local'][tick]*u/2
        left=right=loss
        if mode in ('signed','magnitudes'):
            left=min(loss,(-pos if mode=='signed' else abspos)*u+q4*u*u/2)
            right=min(loss,(neg if mode=='signed' else absneg)*u+q4*u*u/2)
        plus=floor(mid+F(gap,2)-miderr-left)
        minus=ceil(mid-F(gap,2)+miderr+right)
        prev=certify(settings,horizon,eps)
        leak={'axis'+s:v for s,v in prev['axisUpper'].items()}
        leak.update({'single'+s:v for s,v in prev['singleUpper'].items()})
        if mode!='old':
            for key,(p,c) in cap.items():
                leak[key]=min(leak[key],ceil(c*eps**p) if p is not None else 0)
        if mode=='signed' and single_quartics:
            for key,(fourth,sixth) in single_quartics.items():
                leak[key]=min(leak[key],ceil(fourth*u**2+sixth*u**3))
        # Outward-rounding of a half-trillionth midpoint is included in this margin.
        threshold=round(F(plus+minus,2))
        sep=2*min(plus-threshold,threshold-minus)
        margin=F(sep-UNIT//100,UNIT)
        return dict(gapLower=sep,controls=leak,thresholdPico=side*threshold,plusAbove=side==1,
                    sufficientShots5pct=ceil(24/margin**2) if margin>0 else None,
                    works=sep>UNIT//100>max(leak.values()))
    def radius(mode):
        if not judge(F(0),mode)['works']:
            return None
        low,high=0,1000001
        while high-low>1:
            m=(low+high)//2
            if judge(F(m,10**6),mode)['works']:
                low=m
            else:
                high=m
        return low
    values={mode:radius(mode) for mode in ('old','controlsOnly','magnitudes','signed')}
    eps=F(values['signed'] or 0,10**6)
    return dict(tick=tick,time=coeff['time'],T=str(horizon),frozenGapLower=gap,
                oldBestTimeMicros=tolerated(settings,horizon,exclusive=True),
                fixedTimeMicros=values,atRadius=judge(eps,'signed'),atOneTenth=judge(F(1,10),'signed'),
                remainder4Pico=q4,controlPowersAndCaps=cap)


def full_box(arcs,eps,sub,tick,threshold):
    """Independent fixed threshold test for different unknown fields under either hypothesis."""
    count=64
    step=eps/sub
    plus,minus=2*UNIT,-2*UNIT
    axis=single=0
    for i in range(sub+1):
        for j in range(sub+1):
            n,edges,g,p=model(arcs,i*step,j*step,'both')
            masks=[p,1<<(n-2),1<<(n-1)]
            means,err,_=conditional_gap(n,edges,g,[s for s,v in enumerate(g) if v],
                                         T,count,masks,True,return_models=True)
            plus=min(plus,floor(ALPHA*(int(means[0,tick,0])-UNIT*err)))
            minus=max(minus,ceil(ALPHA*(int(means[1,tick,0])+UNIT*err)))
            timed=envelope(means[0]-means[1],2*err,1,0,0,T,masks,[moments24(edges,g,m) for m in masks],count)
            single=max(single,*(r[2] for r in timed['bounds'][1:]))
            for sw in ('A','B'):
                _,_,result=full_node(arcs,i*step,j*step,sw,T,count,True)
                axis=max(axis,result['upper'])
    # Each mean separately has |d_i² C| <= alpha*(2T)^2. Two-coordinate interpolation.
    pad=ceil(UNIT*ALPHA*T**2*step**2)
    plus-=pad
    minus+=pad
    single+=ceil(2*UNIT*F(24,25)**2*T**2*step**2)
    axis+=2*pad
    gap=2*min(plus-threshold,threshold-minus)
    assert gap>UNIT//100>max(axis,single),(gap,axis,single)
    return dict(halfWidth=str(eps),subdivisions=sub,switchParameterPairs=3*(sub+1)**2,
                time=str(T*tick/count),meanPadPico=pad,plusLower=plus,minusUpper=minus,
                fixedThresholdPico=threshold,thresholdGapLower=gap,axisUpper=axis,singleUpper=single)


def float_susceptibilities(arcs,t):
    h=F(1,128)
    base=spectrum(arcs,0,0,[float(t)])[:,0]
    out={'positive':[],'negative':[],'terms':[]}
    for i in (0,1):
        def displaced(step):
            e=[0,0]
            e[i]=float(step)
            return spectrum(arcs,*e,[float(t)])[:,0]-base
        q=(16*displaced(h)-displaced(2*h))/float(12*h*h)
        for key,v in zip(out,(*q,q[0]-q[1])):
            out[key].append(round(float(v),8))
    per=ALPHA*F(20,3)*(2*t)**6*h**4/factorial(6)
    return dict(**out,h=str(h),perModelAnalyticErrorPico=ceil(UNIT*per))


def sign_example(arcs,t,coeff,box):
    # One field takes a prescribed nonzero value, the other remains zero.
    eps=F(1,64)
    lo,hi=coeff['terms'][0]
    remainder=box['remainder4Pico']*eps**4
    change=[floor(lo*eps**2-remainder),ceil(hi*eps**2+remainder)]
    assert box['atRadius']['plusAbove'] and change[0]>0
    times=[float(t)]
    before=spectrum(arcs,0,0,times)[:,0]
    after=spectrum(arcs,float(eps),0,times)[:,0]
    observed=float((after[0]-after[1])-(before[0]-before[1]))
    assert change[0]<=observed*UNIT<=change[1]
    radii=box['fixedTimeMicros']
    assert radii['old']<radii['magnitudes']<radii['signed']
    return dict(fields=[str(eps),'0'],signedChangePico=change,spectrumChange=round(observed,10))


def benchmark():
    """Equal target for both q's of both models and their differences, at a single time."""
    cases=[]
    for name,a,n,k in [('square',(arc(2,1),arc(2,1)),128,116),
                        ('2+4',(arc(2,1),arc(4,2)),256,256)]:
        t=T*k/n
        def split():
            for f in (rule,cubature,trajectory,boundary_moments):
                f.cache_clear()
            return coefficients(a,T,n,k)
        def full():
            return pauli_reference(a,t,F(1999,10**6))
        methods=[('arc',split),('pauli',full)]
        ns={key:[] for key,_ in methods}
        widths={}
        for rep in range(5):  # first repetition warms imports/BLAS
            both=[]
            for key,method in methods[::1 if rep%2==0 else -1]:
                start=perf_counter_ns()
                result=method()
                elapsed=perf_counter_ns()-start
                width=max(y-x for key2 in ('positive','negative','terms') for x,y in result[key2])
                assert width<=4*UNIT//1000
                if rep:
                    ns[key].append(elapsed)
                widths[key]=width
                both.append(result)
            compare(*both,contained=False)
        cases.append(dict(name=name,time=str(t),targetFullWidthPico=4*UNIT//1000,
                          achievedMaxWidthPico=widths,ns=ns,medianMs={k:median(v)/10**6 for k,v in ns.items()}))
    return cases


def run():
    square=(arc(2,1),arc(2,1))
    six=(arc(2,1),arc(4,2))
    at_zero=coefficients(six,T,64,0)
    assert all(at_zero[key]==[[0,0],[0,0]] for key in ('positive','negative','terms'))
    arcs64=[trajectory(*s,T,64) for s in six]
    assert remainder_curve(six,T,64,2,'both')==radius_curve(*arcs64,T,64)
    cases=[
        ('square',square,T,128,116),
        ('2+4',six,T,256,256),
        ('same-end',(arc(4,1),arc(4,1)),F(5),512,472),
        ('opposite-ends',(arc(4,1),arc(4,3)),F(5),512,472),
        ('square-late',square,F(181,64),384,384),
        ('dynamic',(arc(2,1,1,1),arc(4,2,1,-1)),F(3,2),192,192),
        ('signed-nonuniform',(arc(2,1),((1,-2,1,F(1,2)),(F(3,4),-1,2),2,F(-1,2),F(1,2))),
         F(7,4),256,256)]
    rows={}
    for name,a,horizon,n,k in cases:
        t=horizon*k/n
        q=coefficients(a,horizon,n,k)
        ref=pauli_reference(a,t,F(1,50000) if 'end' in name else F(1,10**9))
        compare(ref,q)
        fd=float_susceptibilities(a,t)
        for key,mul in [('positive',1),('negative',1),('terms',2)]:
            for v,(lo,hi) in zip(fd[key],ref[key]):
                # 1e-7 numerical allowance for the non-certified dense spectrum cross-check.
                slack=10**5+mul*fd['perModelAnalyticErrorPico']
                assert lo-slack<=v*UNIT<=hi+slack,(name,key,v,lo,hi)
        row=dict(arcs=a,horizon=str(horizon),ticks=n,tick=k,arc=q,wholePauli=ref,spectrum=fd)
        if name not in ('dynamic','signed-nonuniform'):
            row['box']=box_report(a,horizon,k*128//n,q)
        if name=='square-late':
            row['signExample']=sign_example(a,t,q,row['box'])
        if name in ('dynamic','signed-nonuniform'):
            assert q['terms'][0][0]<0<q['terms'][0][1] and ref['terms'][0][0]*ref['terms'][0][1]>0
        trajectory.cache_clear()
        rows[name]=row
    u=rows['same-end']
    v=rows['opposite-ends']
    assert u['box']['frozenGapLower']==v['box']['frozenGapLower']
    assert v['arc']['terms'][0][1]<u['arc']['terms'][0][0] and u['arc']['terms'][0][1]<u['arc']['terms'][1][0]
    box=full_box(six,F(5,24),8,64,rows['2+4']['box']['atRadius']['thresholdPico'])
    return dict(units='interval endpoints in 1e-12; half-width micro-units in 1e-6',cases=rows,
                completeSixBox=box,timing=benchmark())


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    result=json.loads(json.dumps(run(),default=str))
    if args.verify:
        saved=json.loads(DATA.read_text(encoding='utf8'))
        # Compare deterministic intervals exactly, and floating ED checks at their reported precision.
        for a,b in zip(result['timing'],saved['timing']):
            for key in ('ns','medianMs'):
                del a[key],b[key]
        for key in result['cases']:
            a,b=(data['cases'][key] for data in (result,saved))
            for mode in ('positive','negative','terms'):
                assert np.max(np.abs(np.array(a['spectrum'].pop(mode))-b['spectrum'].pop(mode)))<=3e-7
            if 'signExample' in a:
                assert abs(a['signExample'].pop('spectrumChange')-b['signExample'].pop('spectrumChange'))<2e-9
        assert result==saved
        print('Verified signed interval arithmetic, full Pauli moments, spectra, calibration boxes and timing targets.')
    else:
        DATA.write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
        print(DATA.name)
