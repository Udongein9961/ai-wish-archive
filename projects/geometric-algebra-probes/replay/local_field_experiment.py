"""Reproduce or verify the weak-field certificates and the independent full-model audit."""
import argparse
import json
import platform
from fractions import Fraction as F
from math import ceil, lcm
from pathlib import Path
from statistics import median
from time import perf_counter

import probe_screening as screen  # sets single-thread BLAS variables before importing NumPy
import numpy as np

from local_field_certificate import PRODUCT_SCALE, UNITS, certify, conditional_gap, envelope, moments24, reusable_step
from probe_certificate import fixed_grid, hadamard
from probe_separator import minimum_binary_shots, separator_factors, signal_bound


DATA=Path(__file__).with_name('local-field-results.json')
TARGET=[(1,4,2),(1,3,1),(2,7,-2),(0,7,1),(3,5,1),(0,4,2),(5,6,2),(3,6,1),(1,2,2)]
FIELDS=[-F(1,16),F(5,4),-1,F(3,4),F(1,16),F(1,16),F(1,16),F(1,16)]
TRIANGLES=[(0,1,1),(1,2,1),(2,0,1),(2,3,1),(3,4,1),(4,5,1),(5,3,1)]
SQUARE=[(0,1,-1),(1,2,1),(2,3,1),(3,0,1),(3,4,1),(4,5,-1)]


def cases():
    def row(name,edges,fields,t,base,levels,counts):
        return dict(name=name,edges=edges,fields=[str(F(g)) for g in fields],T=str(t),
                    k=3,base=base,levels=levels,counts=counts)
    heavier=[g if i in (1,2,3) else 4*g for i,g in enumerate(FIELDS)]
    return [
        row('5301-three-cluster',TARGET,FIELDS,F(3,4),[1,2,3],[0,1,2],[8,16,32,64,128]),
        row('same-graph-stronger-background',TARGET,heavier,F(3,4),[1,2,3],[1,2],[64]),
        row('two-triangles-joint-fields',TRIANGLES,[0,0,1,1,0,0],1,[],[0,1,2],[64]),
        row('signed-square-control',SQUARE,[1,F(1,16),-F(3,4),-F(1,16),F(1,16),F(1,16)],
            F(3,4),[0,2],[0,1],[64]),
    ]


def unpack(row):
    return len(row['fields']),row['edges'],list(map(F,row['fields'])),F(row['T']),row['k']


def full_integer(n,edges,fields,t,k,count):
    masks=[p for p in range(1,1<<n) if p.bit_count()<=k]
    flipped=[(a,b,w if j else -w) for j,(a,b,w) in enumerate(edges)]
    a,den,ea,_=fixed_grid(n,edges,fields,t,count)
    b,other,eb,_=fixed_grid(n,flipped,fields,t,count)
    assert den==other
    nums=a[:,masks].astype(object)-b[:,masks].astype(object)
    centers=((nums*UNITS+den//2)//den).astype(np.int64)
    derivatives=[moments24(edges,fields,p) for p in masks]
    interval=envelope(centers,ea+eb+F(1,2*UNITS),1,0,0,t,masks,derivatives,count)
    return nums,den,ea+eb,interval


def full_reused(n,edges,fields,t,k,count,*,masks=None):
    """Full model in X-parity sectors, with one step matrix per sign and sector."""
    total=1<<n
    dim=total//2
    if F(121,100)*total*PRODUCT_SCALE**2>=2**62:
        raise OverflowError("full readout accumulation needs a wider integer type")
    if masks is None:
        masks=[p for p in range(1,total) if p.bit_count()<=k]
    else:
        masks=list(masks)
        if not masks or any(not 0<p<total or p.bit_count()>k for p in masks):
            raise ValueError("probes must be nonempty and within the spin budget")
    denom=lcm(*(F(g).denominator for g in fields),*(F(w).denominator for _,_,w in edges))
    mass=sum(abs(int(F(g)*denom)) for g in fields)+sum(abs(int(F(w)*denom)) for _,_,w in edges)
    low=np.arange(dim,dtype=np.int64)
    parity=np.asarray([int(x).bit_count()%2 for x in low])
    states=np.stack([low+dim*parity,low+dim*(1-parity)])
    diag=sum(int(F(g)*denom)*(1-2*((states>>i)&1)) for i,g in enumerate(fields))[:,:,None]
    xor=(states[0,:,None]^states[0]).ravel()  # same displacement in both sectors
    perm=np.argsort(xor)
    labels,first=np.unique(xor[perm],return_index=True)
    signed=np.zeros((count+1,len(masks)),dtype=object)
    for sign in (1,-1):
        flips=[(low^(((1<<a)^(1<<b))&(dim-1)),int(F(w)*denom)*(sign if j==0 else 1))
               for j,(a,b,w) in enumerate(edges)]
        samples,rad=reusable_step(diag,flips,denom,mass,t/count,count)
        for j,(re,im) in enumerate(samples):
            dist=np.zeros(total,dtype=np.int64)
            power=(re*re+im*im).sum(axis=0).ravel()
            dist[labels]=np.add.reduceat(power[perm],first)
            signed[j]+=sign*hadamard(dist)[masks].astype(object)
    den=total*PRODUCT_SCALE**2
    centers=((signed*UNITS+den//2)//den).astype(np.int64)
    error=2*rad*(2+rad)+F(1,2*UNITS)
    return centers,error,envelope(centers,error,1,0,0,t,masks,[moments24(edges,fields,p) for p in masks],count)


def audit(row,report,approximations):
    n,edges,fields,t,k=unpack(row)
    count=max(row['counts'])
    masks=[p for p in range(1,1<<n) if p.bit_count()<=k]
    nums,den,ref_error,interval=full_integer(n,edges,fields,t,k,count)
    times=np.linspace(0,float(t),count+1)
    spectrum=screen.FullSpectrum(n,edges,list(map(float,fields)),times)
    full=spectrum.scores(masks,list(range(count+1)))
    discrepancy=float(np.max(abs(full-nums.astype(float)/den)))
    assert discrepancy<float(ref_error)
    comparisons={}
    for degree,(centers,radius,tail) in approximations.items():
        max_residual=0
        for j in range(count+1):
            residual=max(abs(nums[j]*UNITS-centers[j].astype(object)*den))
            max_residual=max(max_residual,residual)
            allowance=radius+tail*(t*j/count)**(2*(degree+1))
            assert F(residual,den*UNITS)<=allowance+ref_error
            assert max(abs(full[j]-centers[j]/UNITS))<=float(allowance)+3e-13
        # Probe-by-probe continuous-time intervals must intersect independently.
        bounds=report['levels'][str(degree)]['grids'][str(count)]['bounds']
        assert all(p==q and lo<=v and u<=hi for (p,lo,hi),(q,u,v) in zip(bounds,interval['bounds']))
        comparisons[str(degree)]=dict(entries=full.size,maxObservedGridDiscrepancyPico=ceil(F(max_residual,den)))
    observed=abs(full)*np.array([float(F(24,25)**(2*p.bit_count())) for p in masks])
    best=float(observed.max())
    # Probes related by symmetry may differ by last-bit floating-point effects.
    winners=np.argwhere(observed>=best-1e-13)
    return dict(fullInteger=interval,fullIntegerGridRadius=str(ref_error),
                spectrumVsIntegerMax=discrepancy,comparisons=comparisons,
                spectrumGridPeak=best,spectrumPeakSamples=[[masks[i],int(j)] for j,i in winners])


def dense_moment_test(edges,fields):
    n=len(fields)
    z=np.arange(1<<n)
    scale=lcm(*(F(g).denominator for g in fields),*(F(w).denominator for _,_,w in edges))
    matrices=[]
    for sign in (1,-1):
        d=sum(int(F(w)*scale)*(sign if j==0 else 1)*(1-2*(((z>>a)^(z>>b))&1))
              for j,(a,b,w) in enumerate(edges))
        h=np.diag(d)
        for j,g in enumerate(fields):
            h[z,z^(1<<j)]+=int(F(g)*scale)
        matrices.append(h)
    count=0
    for mask in range(1,1<<n):
        p=np.eye(len(z),dtype=np.int64)[z^mask]
        mu=[F(0),F(0)]
        for h in matrices:
            c=p
            for order in (1,2):
                c=h@c-c@h
                # Avoid overflow in the squared norm regardless of coefficient size.
                mu[order-1]+=F(int((c.astype(object)**2).sum()),len(z)*scale**(2*order))
        assert tuple(mu)==moments24(edges,fields,mask)
        count+=1
    return count


def rank_and_counterexample(results):
    target,stress,triangles,square=results
    assert str(F(24,25)**2*signal_bound(separator_factors(8,TARGET),TARGET,FIELDS,F(3,4)))=='729/625'
    levels=target['local']['levels']
    q0,q1,q2=(levels[str(j)]['grids']['128'] for j in range(3))
    assert q0['upper']>UNITS//100 and q1['upper']<UNITS//1000 and q2['lower']>0
    assert set(q2['possiblePeakTicks'])=={'35','67'}
    def swap(v):
        return {5:6,6:5}.get(v,v)
    def signature(edges):
        return sorted((min(a,b),max(a,b),w) for a,b,w in edges)
    assert signature(TARGET)==signature([(swap(a),swap(b),w) for a,b,w in TARGET])
    assert all(FIELDS[i]==FIELDS[swap(i)] for i in range(8))
    assert sum(1<<swap(i) for i in range(8) if 35&(1<<i))==67
    assert TARGET[0][:2]==tuple(swap(i) for i in TARGET[0][:2])
    random_lo=F(sum(lo for _,lo,_ in q2['bounds']),len(q2['bounds']))
    random_hi=F(sum(hi for _,_,hi in q2['bounds']),len(q2['bounds']))
    target['rank']=dict(equallyOptimal=[35,67],otherUpper=max(hi for p,_,hi in q2['bounds'] if p not in (35,67)),
                        randomProbeMeanPeak=[int(random_lo),ceil(random_hi)],
                        minimumBinaryShots=minimum_binary_shots(F(q2['upper'],UNITS)))
    assert stress['local']['levels']['1']['grids']['64']['upper']>UNITS//100
    assert square['local']['levels']['1']['grids']['64']['lower']>UNITS//100
    assert {2,3}<=set(separator_factors(6,TRIANGLES)['sites'])
    # Certify the specified mask at the specified endpoint as well as its whole-window peak.
    centers,radius,_=conditional_gap(6,TRIANGLES,[0,0,1,1,0,0],(2,3),F(1),64,[26])
    lower=int((F(abs(int(centers[-1,0])))-radius*UNITS)*F(24,25)**6)
    assert lower>UNITS//100
    triangles['witness']=dict(mask=26,time='1',pointLower=lower,zeroWhenEitherFieldDeleted=True)


def timed_decision(row):
    args=unpack(row)
    def local(reuse):
        report,_=certify(*args,row['base'],levels=(1,),count=16,reuse_step=reuse)
        return report['levels']['1']['grids']['16']['upper']
    methods={'local':lambda:local(False),'fullInteger':lambda:full_integer(*args,16)[-1]['upper'],
             'localReusedStep':lambda:local(True),'fullReusedStep':lambda:full_reused(*args,16)[-1]['upper']}
    expected={key:func() for key,func in methods.items()}
    assert max(expected.values())<UNITS//100
    samples={key:[] for key in methods}
    for rep in range(8):
        order=list(methods)
        shift=rep%len(order)
        order=order[shift:]+order[:shift]
        for key in (order if rep<len(order) else reversed(order)):
            start=perf_counter()
            value=methods[key]()
            samples[key].append((perf_counter()-start)*1000)
            assert value==expected[key]
    return dict(steps=16,upper=expected,ms=samples,medianMs={k:median(v) for k,v in samples.items()})


def check_reuse(row,report):
    args=unpack(row)
    count=16
    nums,den,ref_error,ordinary_full=full_integer(*args,count)
    centers,radius,global_interval=full_reused(*args,count)
    assert max(abs(centers.astype(object)*den-nums*UNITS).flat)<=den*UNITS*(radius+ref_error)
    local,approx=certify(*args,row['base'],levels=(1,),count=count,reuse_step=True)
    restricted,a,tail=approx[1]
    for j in range(count+1):
        delta=max(abs(restricted[j].astype(object)*den-nums[j]*UNITS))
        assert delta<=den*UNITS*(a+ref_error+tail*(args[3]*j/count)**4)
    lb,ub=report['levels']['2']['grids']['128']['lower'],report['levels']['2']['grids']['128']['upper']
    reduced=local['levels']['1']['grids']['16']
    assert max(lb,reduced['lower'],global_interval['lower'])<=min(ub,reduced['upper'],global_interval['upper'])
    ordinary_local,_=certify(*args,row['base'],levels=(1,),count=count)
    decision_upper=dict(local=ordinary_local['levels']['1']['grids']['16']['upper'],
                        fullInteger=ordinary_full['upper'],localReusedStep=reduced['upper'],
                        fullReusedStep=global_interval['upper'])
    return dict(entries=int(nums.size),decisionUpper=decision_upper,
                fullGridRadius=str(radius),localGridNumericRadius=str(a))


def run():
    rows=[]
    pending=[]
    for row in cases():
        local,approx=certify(*unpack(row),row['base'],levels=row['levels'],
                             count=max(row['counts']),subcounts=row['counts'])
        rows.append(dict(case=row,local=local))
        pending.append(approx)
    # All local certificates have been built before either full-model reference is called.
    for result,approx in zip(rows,pending):
        result['audit']=audit(result['case'],result['local'],approx)
    rank_and_counterexample(rows)
    moment_count=sum(dense_moment_test(*unpack(r['case'])[1:3]) for r in rows if len(r['case']['fields'])==6)
    return dict(units=UNITS,rows=rows,denseMomentMasks=moment_count,
                reusedStepCheck=check_reuse(rows[0]['case'],rows[0]['local']))


def verify(result,saved):
    # Every certified endpoint, survivor, witness and integer comparison is deterministic.
    for current,prior in zip(result['rows'],saved['rows'],strict=True):
        new,old=current['audit'],prior['audit']
        for key in ('spectrumVsIntegerMax','spectrumGridPeak'):
            assert abs(new[key]-old[key])<3e-13
            new[key]=old[key]
    assert json.loads(json.dumps(result))==saved


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    opts=parser.parse_args()
    result=run()
    if opts.verify:
        saved=json.loads(DATA.read_text(encoding='utf8'))
        verify(result,saved['certificates'])
        assert result['reusedStepCheck']['decisionUpper']==saved['timing']['upper']
        assert {k:median(v) for k,v in saved['timing']['ms'].items()}==saved['timing']['medianMs']
        print('Verified all local intervals, full-model audits, optimal probes, controls and dense moments.')
    else:
        timings=timed_decision(result['rows'][0]['case'])
        data=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,
                                   cpu=platform.processor(),blasThreads=1),
                  certificates=result,timing=timings)
        DATA.write_text(json.dumps(data,ensure_ascii=False,separators=(',',':'))+'\n',encoding='utf8')
        print('Wrote',DATA.name)
