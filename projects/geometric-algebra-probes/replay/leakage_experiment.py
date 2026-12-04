"""Reproduce the fourth-order jets, three-setting obstruction, and continuous calibration certificate."""
import argparse
from fractions import Fraction as F
import json
from math import ceil,comb,floor,lcm
from pathlib import Path
from time import perf_counter_ns

from leakage_box import SIX,bilinear_unit_box,box,node,time_moment,weights,window_obstruction
from quartic_leakage import CHECK_MOD,POWERS,SINGLE,digest,finite_readout,quartic
from residual_experiment import T,arc,model,screen
from local_field_certificate import conditional_gap
from signed_experiment import box_report,coefficients,remainder_curve,spectrum
from residual_arc import ALPHA,UNIT
import numpy as np


OUTPUT=Path(__file__).with_name('quartic-leakage-results.json')
OLD=F(207540,10**6)


def physical_check(arcs,leaf,degree):
    """All directional moments modulo a prime in physical Z-basis blocks of both static leaves."""
    n,edges,fields,_=model(arcs,0,0,'both')
    ring=n-2
    d=1<<ring
    if any(fields[ring:]) or ring>6:
        raise ValueError('this modular audit uses two static leaves and at most six ring spins')
    scale=lcm(*(F(v).denominator for v in [*fields,*(w for _,_,w in edges)]))
    idx=np.arange(d)
    z=[np.broadcast_to(1-2*((idx>>i)&1),(4,d)) for i in range(ring)]
    z.extend((1-2*((np.arange(4)>>j)&1))[:,None] for j in (0,1))
    flips=[(idx^(1<<i),int(g*scale)) for i,g in enumerate(fields[:ring]) if g]
    marked=(idx^1,idx^(1<<len(arcs[0][0])))
    leaf_flip=np.arange(4)^(1<<leaf)
    modulus=CHECK_MOD
    norm=pow(4*d,-1,modulus)
    checks=[]
    # Tested weights obey the int64 guard for both squaring and sparse stencils.
    mass=sum(abs(int(w*scale)) for _,_,w in edges)+sum(abs(int(g*scale)) for g in fields)+2*scale
    assert max(4*d*d*5*modulus**2,4*mass*modulus)<2**62
    for direction in ((1,0),(0,1),(1,1)):
        rows=[]
        for sign in (1,-1):
            energy=sum((sign if j==0 else 1)*int(w*scale)*z[a]*z[b] for j,(a,b,w) in enumerate(edges))
            diag=energy[:,:,None]-energy[leaf_flip,None,:]
            jets=np.zeros((5,4,d,d),dtype=np.int64)
            jets[0]=np.eye(d,dtype=np.int64)
            moments=[0]
            for _ in range(degree//2):
                after=jets*diag
                for perm,g in flips:
                    after+=g*(jets[:,:,perm,:]-jets[:,:,:,perm])
                for bit,active in enumerate(direction):
                    if active:
                        perm=marked[bit]
                        after[1:]+=scale*(jets[:-1,:,perm,:]-jets[:-1,:,:,perm])
                jets=after%modulus
                value=int((jets*jets[::-1]).sum())*norm%modulus
                moments.append(value)
            rows.append(moments)
        checks.append(digest([a-b for a,b in zip(*rows)]))
    return checks


def spectral(arcs,leaf,e0,e1):
    n,edges,g,_=model(arcs,e0,e1,'both')
    times=np.arange(73)*float(T)/72
    eig=screen.FullSpectrum(n,[(a,b,float(w)) for a,b,w in edges],list(map(float,g)),times)
    gap=float(SINGLE)*eig.scores([1<<(n-2+leaf)],list(range(73)))[:,0]
    return dict(atT=float(gap[-1]),samplePeak=float(max(abs(gap))))


def finite_budget(shots):
    """Find a sufficient radius, in thousandths; each returned margin is independently checked."""
    low,high=0,1021
    while high-low>1:
        trial=(low+high)//2
        row=box(F(trial,1000),F(1,8),9)
        if row['works'] and row['shots5pct']<=shots:
            low=trial
        else:
            high=trial
    if not low:
        return dict(budget=shots,delta=None)
    row=box(F(low,1000),F(1,8),9)
    assert row['works'] and row['shots5pct']<=shots
    return dict(budget=shots,delta=row['delta'],certifiedShots=row['shots5pct'],
                separation=row['separation'],threshold=row['threshold'])


def necessary_shots(delta):
    """Two allowed Bernoulli models with adversarial drift at the certified time T."""
    means=[]
    for sign,e1 in enumerate((0,delta)):
        n,edges,g,p=model(SIX,delta,e1,'both')
        values,err,_=conditional_gap(n,edges,g,[i for i,w in enumerate(g) if w],T,72,[p],
                                     False,return_models=True)
        center=F(int(values[sign,-1,0]),UNIT)
        drift=F(-1 if sign==0 else 1,200)
        means.append((ALPHA*(center-err)+drift,ALPHA*(center+err)+drift))
    d=max(abs(means[0][0]-means[1][1]),abs(means[0][1]-means[1][0]))
    b=max(map(abs,means[1]))
    assert b<1
    # log(19) = 2 arctanh(9/10); a finite positive partial sum is a lower bound.
    log19=sum(2*F(9,10)**(2*j+1)/(2*j+1) for j in range(24))
    lower=ceil(F(9,10)*log19*(1-b*b)/d**2)
    return dict(delta=str(delta),time=str(T),postDriftGapUpperPico=ceil(d*UNIT),
                postDriftMeansPico=[[floor(x*UNIT),ceil(y*UNIT)] for x,y in means],necessaryShots5pct=lower)


def spectrum_audit(large,obstruction):
    delta=F(large['delta'])
    grid=np.arange(73)*float(T)/72
    inputs=[(delta,0),(delta,delta),(F(1,3),F(-7,8)),(F(-7,8),F(1,3))]
    rows=[]
    for a,b in inputs:
        means=spectrum(SIX,a,b,[float(T)])[:,0]
        assert UNIT*means[0]>=large['plusLower'] and UNIT*means[1]<=large['minusUpper']
        caps=[]
        for sw in ('both','A','B'):
            n,edges,g,p=model(SIX,a,b,sw)
            spec=screen.FullSpectrum(n,edges,list(map(float,g)),grid)
            probes=[1<<(n-2),1<<(n-1)] if sw=='both' else [p]
            alpha=SINGLE if sw=='both' else ALPHA
            peaks=np.max(abs(spec.scores(probes,list(range(73)))),axis=0)*float(alpha)
            caps.extend(float(x) for x in peaks)
        assert all(UNIT*x<=v for x,v in zip(caps,large['singleUpper']+large['axisUpper']))
        rows.append(dict(fields=[str(a),str(b)],jointAtT=[round(float(v),11) for v in means],
                         controlSamplePeaks=[round(v,11) for v in caps]))
    assert all(np.allclose(rows[2][k],rows[3][k],rtol=0,atol=2e-11)
               for k in ('jointAtT','controlSamplePeaks'))
    e=F(obstruction['delta'])
    curves=np.array([spectrum(SIX,a,b,grid) for a,b in ((0,0),(e,0),(e,e))])
    peaks=[float((curves[:,i].min(axis=0)-curves[:,1-i].max(axis=0)).max()) for i in (0,1)]
    assert all(UNIT*v<=u for v,u in zip(peaks,obstruction['orientedSeparationUpper']))
    return dict(heldOut=rows,obstructionSamplePeaks=[round(v,11) for v in peaks])


def interpolation_check():
    for degree in (7,9,11):
        for s in (F(1),F(17,50)):
            indices,mat,den,_=weights(degree,s)
            x=F(5,13)
            basis=[comb(degree,i)*x**i*(1-x)**(degree-i) for i in range(degree+1)]
            evaluation=np.array(basis,dtype=object)@mat
            for p in range(degree+1):
                assert sum(w*i**p for i,w in zip(indices,evaluation))/den==(s*x)**p
    assert time_moment(((0,1,-2),),(0,0),1)==2*4**8


def run():
    interpolation_check()
    result={}
    jets={}
    for name,arcs,leaves,tick in [('six',SIX,(0,1),128),('square',(arc(2,1),arc(2,1)),(0,),116)]:
        rows=[]
        for leaf in leaves:
            start=perf_counter_ns()
            row=quartic(arcs,leaf,T)
            t1=perf_counter_ns()
            check=physical_check(arcs,leaf,row['degree'])
            t2=perf_counter_ns()
            assert check==row['momentDigests']
            row.update(physicalDigests=check,integerJetMs=(t1-start)/10**6,modularAuditMs=(t2-t1)/10**6)
            rows.append(row)
        caps={}
        for i,key in enumerate(('A','B')):
            terms=rows[min(i,len(rows)-1)]['terms']  # square leaves exchanged by ring reflection
            fourth=sum(max(map(abs,row['window'])) for row in terms.values())
            sixth=remainder_curve(arcs,T,128,6,key)[-1]
            caps['single'+key]=(fourth,sixth)
        coeff=coefficients(arcs,T,256 if name=='six' else 128,tick*(2 if name=='six' else 1))
        radii=box_report(arcs,T,tick,coeff,single_quartics=caps)
        jets[name]=dict(leaves=rows,controlCaps=caps,box=radii)
    result['jets']=jets
    points=[]
    for e0,e1,leaf in [(F(1,8),F(1,8),0),(OLD,OLD,0),(OLD,OLD,1),(F(1,4),F(-1,8),1)]:
        exact=finite_readout(SIX,leaf,e0,e1,T)
        spec=spectral(SIX,leaf,e0,e1)
        lo,hi=exact['atTAtto']
        assert lo/10**18-5e-14<=spec['atT']<=hi/10**18+5e-14
        assert spec['samplePeak']<=max(map(abs,exact['window']))/UNIT+5e-14
        terms=jets['six']['leaves'][leaf]['terms']
        intervals=[(terms[''.join(map(str,p))]['atTAtto'],e0**p[0]*e1**p[1]) for p in POWERS]
        fourth=[floor(sum(pair[0]*w for pair,w in intervals)),ceil(sum(pair[1]*w for pair,w in intervals))]
        points.append(dict(e0=str(e0),e1=str(e1),leaf=leaf,exact=exact,spectrum=spec,quarticAtto=fourth))
    assert points[0]['exact']['atTAtto'][0]>0 and points[1]['quarticAtto'][0]>0>points[1]['exact']['atTAtto'][1]
    result['finite']=points
    result['oldBoxSingles']=box(OLD,F(1,16),9,singles_only=True)
    assert max(result['oldBoxSingles']['singleUpper'])<UNIT//10**6
    # The same physical nodes supply both the order-nine and the order-eleven enclosures.
    widths=[(F(1),9),(F(51,50),9),(F(51,50),11),(F(10204,10000),11)]
    result['largeBoxes']=[box(d,F(1,8),k) for d,k in widths]
    result['previousRadiusClass']=box(OLD,F(1,8),9)
    result['bilinearUnit']=bilinear_unit_box()
    result['finiteShotBoxes']=[finite_budget(n) for n in (10**6,10**7)]
    result['shotLowerBounds']=[necessary_shots(d) for d in (F(1),F(2551,2500))]
    result['obstruction']=window_obstruction(F(20409,20000))
    assert result['obstruction']['impossible'] and result['largeBoxes'][-1]['works']
    result['spectralBoxAudit']=spectrum_audit(result['largeBoxes'][-1],result['obstruction'])
    result['cache']=dict(uniqueNodes=node.cache_info().currsize)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    data=json.loads(json.dumps(run()))
    if args.verify:
        old=json.loads(OUTPUT.read_text(encoding='utf-8'))
        for doc in (old,data):
            for case in doc['jets'].values():
                for row in case['leaves']:
                    for key in ('integerJetMs','modularAuditMs'):
                        del row[key]
        for u,v in zip(data['finite'],old['finite']):
            x,y=u.pop('spectrum'),v.pop('spectrum')
            assert all(abs(x[k]-y[k])<5e-14 for k in x)
        x,y=(d.pop('spectralBoxAudit') for d in (data,old))
        assert np.allclose(x['obstructionSamplePeaks'],y['obstructionSamplePeaks'],rtol=0,atol=2e-11)
        for a,b in zip(x['heldOut'],y['heldOut']):
            assert a['fields']==b['fields']
            assert all(np.allclose(a[k],b[k],rtol=0,atol=2e-11) for k in ('jointAtT','controlSamplePeaks'))
        assert data==old
        print('Verified exact quartic jets, dense modular moments, finite fields, parameter boxes and all-time obstruction.')
    else:
        OUTPUT.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
        print(OUTPUT.name)
