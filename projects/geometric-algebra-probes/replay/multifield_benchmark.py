"""Two- and three-field probe screening. Run with Python 3 and NumPy."""
from fractions import Fraction
from pathlib import Path
from statistics import median
from time import perf_counter
import argparse
import json
import platform

import probe_screening as screen  # establishes the shared single-thread BLAS settings
import numpy as np
from probe_certificate import audit, fixed_grid
from probe_separator import select_with_tolerance, separator_factors, signal_bound

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'multifield-results.json'
METHODS=('full','walsh','exact_coarse','adaptive','walsh_adaptive','shared_grid','shared_tol',
         'routed','walsh_proxy','few_2','few_3','few_uncompressed','few_routed','uniform_tol')


def make_case(kind,n,seed,label,strengths,horizon,group):
    edges=screen.graph(kind,n,seed)
    rng=np.random.default_rng(seed+31000)
    fields=(rng.choice([-2,-1,1,2],size=n)/32).tolist()
    # Fix the first field at a target endpoint. Use graph distance to vary the
    # interaction between retained sites without choosing layouts by signal.
    dist=np.full((n,n),n)
    np.fill_diagonal(dist,0)
    for a,b,_ in edges:
        dist[a,b]=dist[b,a]=1
    for j in range(n):
        dist=np.minimum(dist,dist[:,[j]]+dist[[j],:])
    chosen=[edges[0][0]]
    while len(chosen)<len(strengths):
        remaining=[i for i in range(n) if i not in chosen]
        direction=-1 if 'spread' in label else 1
        chosen.append(min(remaining,key=lambda i:(direction*min(dist[i,j] for j in chosen),i)))
    for i,g in zip(chosen,strengths):
        fields[i]=g
    return dict(graph=kind,n=n,k=2 if n==6 else 3,seed=seed,label=label,
                group=group,edges=edges,fields=fields,T=str(horizon))


def cases():
    prior=json.loads((ROOT/'probe-screening-results.json').read_text(encoding='utf8'))
    result=[]
    for row in prior['rows']:
        if row['regime']=='strong' and row['methods']['routed']['route']=='walsh_adaptive':
            case={key:row[key] for key in ('graph','n','k','seed','edges','fields','T')}
            result.append(dict(**case,label='previous_dense',group='previous'))
    assert len(result)==10
    profiles={'two_cluster':[1.25,-1.], 'two_spread':[1.25,-1.],
              'three_cluster':[1.25,-1.,.75], 'three_spread':[1.25,-1.,.75],
              'four_spread':[1.25,-1.,.75,-.625], 'three_spread_short':[1.25,-1.,.75]}
    for kind,n,seed in [('ladder',6,4109),('random',7,4111),('ladder',8,4127)]:
        for label,values in profiles.items():
            t=Fraction(1,4) if label.endswith('short') else Fraction(3,4)
            result.append(make_case(kind,n,seed,label,values,t,'development'))
    # Prespecified sequences; no selection on timing, accuracy, or actual signal.
    for n,start in [(6,5100),(7,5200),(8,5300)]:
        accepted=0
        for seed in range(start,start+100):
            edges=screen.graph('unplanted',n,seed)
            if screen.sign_symmetry(edges,n):
                continue
            labels=['two_cluster','three_spread','four_spread'] if accepted==0 else [
                'two_spread','three_cluster','three_spread_short']
            for label in labels:
                t=Fraction(1,4) if label.endswith('short') else Fraction(3,4)
                result.append(make_case('unplanted',n,seed,label,profiles[label],t,'holdout'))
            accepted+=1
            if accepted==2:
                break
        assert accepted==2
    result.append(make_case('bridge',6,5319,'blind_control',[1.25,-1.,.75],Fraction(3,4),'control'))
    # New graphs after the quotient-kernel and shared-time baselines were frozen.
    for n,start in [(6,6100),(7,6200),(8,6300)]:
        seed=next(s for s in range(start,start+100) if not screen.sign_symmetry(screen.graph('unplanted',n,s),n))
        for label in ('two_spread','three_cluster'):
            result.append(make_case('unplanted',n,seed,label,profiles[label],Fraction(3,4),'post_holdout'))
    return result


def check_formula():
    max_spectrum=max_integer=0.
    checks=integer_checks=0
    counts={}
    for n,seed in [(4,9101),(5,9109),(6,9113)]:
        edges=screen.graph('random',n,seed)
        fields=([1.,-.5,1.25,-.75,.25,-1.25])[:n]
        flipped=[(a,b,w if i else -w) for i,(a,b,w) in enumerate(edges)]
        masks=list(range(1<<n))
        times=np.arange(17,dtype=float)/32
        # Test arbitrary coordinate order, identity probe, zero fields and degeneracy.
        sets=[[],[n-1],[n-1,0],[2,0,n-1]]
        if n==4:
            sets += [[1,2],[3,1,0],list(range(n))]
        for sites in sets:
            kept=[g if i in sites else 0. for i,g in enumerate(fields)]
            pair=screen.few_field_proxy(n,edges,fields,times,masks,sites,return_models=True)
            for e,curves in zip((edges,flipped),pair):
                full=screen.previous['full_reference'](n,e,kept,masks,times).T
                max_spectrum=max(max_spectrum,float(np.max(abs(curves-full))))
                checks+=curves.size
                if n<=5 and len(sites) in (2,3):
                    integer,den,err,_=fixed_grid(n,e,kept,Fraction(1,2),16)
                    diff=float(np.max(abs(curves-integer/den)))
                    max_integer=max(max_integer,diff)
                    assert diff<=float(err)+1e-13
                    integer_checks+=curves.size
            key=str(len(sites))
            counts[key]=counts.get(key,0)+1
    assert max_spectrum<1e-11
    return dict(fullEntries=checks,integerEntries=integer_checks,maxFullError=max_spectrum,
                maxIntegerDifference=max_integer,siteSetCounts=counts)


def inputs(case):
    return case['n'],case['k'],case['edges'],case['fields'],Fraction(case['T'])


def long_path_bounds():
    results=[]
    for length in (1,4,8,32,128):
        last=2+length
        n=last+3
        edges=[(0,1,1),(1,2,1),(2,0,1)]+[(2+i,3+i,1) for i in range(length)]
        edges += [(last,last+1,1),(last+1,last+2,1),(last+2,last,1)]
        fields=[Fraction(1,2) if 2<=i<=last else Fraction(1) for i in range(n)]
        factors=separator_factors(n,edges)
        bound=signal_bound(factors,edges,fields,Fraction(3,4))
        assert factors['sites']==list(range(2,last+1))
        assert len(factors['edges'])==length+6
        assert bound==2*Fraction(9,32)**(length+1)
        results.append(dict(length=length,n=n,sites=factors['sites'],upperBeforeReadout=str(bound)))
    return results


def certify(case,results):
    n,k,edges,fields,horizon=inputs(case)
    masks=[p for p in range(1,1<<n) if p.bit_count()<=k]
    chosen=results['few_routed']
    count=chosen['count']
    times=np.linspace(0.,float(horizon),count+1)
    spectrum=screen.FullSpectrum(n,edges,fields,times)
    sampled=spectrum.scores(masks,np.arange(count+1))
    indices=np.arange(0,count+1,count//16)
    residuals={}
    for budget in (2,3):
        keep=screen.strongest_sites(fields,budget)
        curves,mass=screen.few_field_proxy(n,edges,fields,times[indices],masks,keep)
        raw,_=screen.few_field_proxy(n,edges,fields,times[indices],masks,keep,quotient=False)
        compression_error=float(np.max(abs(raw-curves)))
        assert compression_error<1e-11
        diff=abs(curves-sampled[indices])
        bound=4*mass*times[indices]**2
        assert np.all(diff<=bound[:,None]+1e-11)
        residuals[budget]=dict(keep=keep,mass=mass,windowBound=float(bound[-1]),
                               coarseMaxError=float(diff.max()),quotientError=compression_error)
    cert=audit(n,edges,fields,horizon,count,masks,chosen['mask'],chosen['tick'],results,screen.EPS,sampled)
    return cert,residuals


def check_unverified_choices(row):
    """Measure the cost of treating the reduced Hamiltonian as the final answer."""
    n,k,edges,fields,horizon=inputs(row)
    masks=[p for p in range(1,1<<n) if p.bit_count()<=k]
    selected=row['methods']['few_routed']
    count=selected['count']
    times=np.linspace(0.,float(horizon),count+1)
    visibility=np.array([.96**(2*p.bit_count()) for p in masks])
    cert=row['certificate']
    competitors={p:hi for p,_,hi in cert['bounds']}
    evidence={}
    for budget in (2,3):
        sites=screen.strongest_sites(fields,budget)
        best=(-1.,0,0)
        for start in range(0,count+1,32):
            curves,_=screen.few_field_proxy(n,edges,fields,times[start:start+32],masks,sites)
            scores=abs(curves)*visibility
            it,ix=np.unravel_index(scores.argmax(),scores.shape)
            if scores[it,ix]>best[0]:
                best=(float(scores[it,ix]),masks[ix],int(start+it))
        predicted,mask,tick=best
        evidence[str(budget)]=dict(mask=mask,tick=tick,predicted=predicted,
                                    maskLossLower=max(0,cert['achieved']-competitors[mask])/cert['units'])
    return evidence


def benchmark():
    rows=[]
    for case_number,case in enumerate(cases()):
        args=inputs(case)
        results,samples={},{name:[] for name in METHODS}
        for repeat in range(-1,7):
            offset=(repeat+1+case_number)%len(METHODS)
            for name in METHODS[offset:]+METHODS[:offset]:
                start=perf_counter()
                results[name]=select_with_tolerance(*args) if name=='uniform_tol' else screen.solve(name,*args)
                ms=(perf_counter()-start)*1000
                if repeat>=0:
                    samples[name].append(ms)
        ref=results['full']['gap']
        assert max(abs(r['gap']-ref) for name,r in results.items() if name not in ('shared_tol','uniform_tol'))<1e-10
        start=perf_counter()
        cert,residuals=certify(case,results)
        n,_,edges,fields,horizon=args
        factors=separator_factors(n,edges)
        cap=Fraction(24,25)**2*signal_bound(factors,edges,fields,horizon)
        assert ref<=float(cap)+1e-10
        rows.append(dict(**case,methods=results,ms=samples,medians={m:median(v) for m,v in samples.items()},
                         certificate=cert,proxyChecks=residuals,separators=factors,uniformUpper=str(cap),
                         auditMs=(perf_counter()-start)*1000))
        print(case['seed'],case['label'],results['few_routed']['route'],flush=True)
    for row in rows:
        row['proxyOnly']=check_unverified_choices(row)
    return dict(python=platform.python_version(),numpy=np.__version__,cpu=platform.processor(),
                threads=1,repetitions=7,formula=check_formula(),pathBounds=long_path_bounds(),rows=rows)


def verify(data):
    formula=check_formula()
    assert long_path_bounds()==data['pathBounds']
    for key in ('fullEntries','integerEntries','siteSetCounts'):
        assert formula[key]==data['formula'][key]
    for row in data['rows']:
        expected=row['methods']['few_routed']
        repeated=screen.solve('few_routed',*inputs(row))
        assert repeated['route']==expected['route'] and abs(repeated['gap']-expected['gap'])<1e-10
        cert,residuals=certify(row,{**row['methods'],'repeat':repeated})
        for name in ('bounds','globalUpper','achieved','unique'):
            assert cert[name]==row['certificate'][name]
        for name,margin in row['certificate']['pruneMargins'].items():
            assert cert['pruneMargins'][name]==margin
        for budget,check in residuals.items():
            saved=row['proxyChecks'][str(budget)]
            assert check['keep']==saved['keep'] and check['mass']==saved['mass']
            assert abs(check['coarseMaxError']-saved['coarseMaxError'])<1e-10
        n,_,edges,fields,horizon=inputs(row)
        factors=separator_factors(n,edges)
        assert json.loads(json.dumps(factors))==row['separators']
        cap=Fraction(24,25)**2*signal_bound(factors,edges,fields,horizon)
        assert str(cap)==row['uniformUpper']
        for budget,choice in check_unverified_choices(row).items():
            saved=row['proxyOnly'][budget]
            assert choice['maskLossLower']==saved['maskLossLower'] and abs(choice['predicted']-saved['predicted'])<1e-10
    print(f"Verified {len(data['rows'])} full-window certificates and the reduced-model formula.")


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    parser.add_argument('--output',type=Path,default=DATA)
    args=parser.parse_args()
    if args.verify:
        verify(json.loads(args.output.read_text(encoding='utf8')))
    else:
        result=benchmark()
        args.output.write_text(json.dumps(result,indent=2),encoding='utf8')
