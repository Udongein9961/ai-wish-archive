"""Reproducible two-boundary rank proofs and independent whole-model audits."""
import argparse
import json
import platform
from fractions import Fraction as F
from math import ceil, comb
from pathlib import Path
from random import Random
from statistics import median
from time import perf_counter

from local_field_experiment import TARGET, FIELDS, full_integer, full_reused, screen
import numpy as np

from ring_experiment import ring_benchmark, ring_checks
from ring_probes import ring_budget_bound, ring_order
from two_boundary_certificate import UNITS, _bridges_between, _kappa, core_controls, prepare, prove_tie, rank, refine


DATA=Path(__file__).with_name('two-boundary-results.json')
T=F(3,4)
SQUARE=[(0,1,1),(1,2,1),(2,3,1),(3,0,1)]
WEDGE=[(0,1,1),(0,2,1)]


def case(name,edges,g,private,boundary,k,t=T,pieces=64):
    return dict(name=name,edges=edges,fields=g,private=private,boundary=boundary,k=k,t=t,pieces=pieces)


def inputs(row):
    return (len(row['fields']),row['edges'],row['fields'],row['private'],row['boundary'],row['k'])


def examples():
    rows=[]
    for sym in (False,True):
        inner=SQUARE.copy()
        if not sym:
            inner[1]=(1,2,-1)
        inner+=[(0,4,1),(1 if sym else 2,5,1)]
        rows.append(case('parity-rank' if sym else 'universal-rank',inner+[(4,6,1),(5,6,1)],
                         [F(1,2),-1,F(3,4),F(1,4),0,0,1],list(range(4)),[4,5],2 if sym else 3))
    for name,outer in [('odd',[(3,4,1),(4,5,1)]),('even',[(3,5,1),(4,5,1)])]:
        e=WEDGE+[(1,3,1),(2,4,1)]+outer
        rows.append(case(name,e,[0]*6,[0],[1,2],3))
    e=rows[-1]['edges']+[(5,6,2)]
    for label,g in [('static-fork',[0]*7),('dynamic-fork',[0,0,0,1,-1,1,2])]:
        rows.append(case(label,e,g,[0],[1,2],2,F(9,4),128))
    rows.append(case('old-square',WEDGE+[(1,3,1),(2,3,1)],[0]*4,[0],[1,2],2))
    g=FIELDS.copy()
    g[4]=g[7]=0
    rows.append(case('5301-frozen-4-7',TARGET,g,[1,2,3,5,6],[4,7],3))
    # Fixed seed range, with no instance or outcome filtering.
    for seed in range(5610,5622):
        rng=Random(seed)
        weight=lambda:rng.choice([-2,-1,1,2])
        edges=[(0,1,weight()),(0,2,weight()),(1,3,weight()),(2,4,weight()),
               (4,5,weight()),(5,3,weight())]
        for a,b in [(0,3),(2,3),(4,3),(2,5)]:
            if rng.random()<.5:
                edges.append((a,b,weight()))
        fields=[F(weight(),2),F(weight(),2),0,0,F(weight(),2),F(weight(),2)]
        rows.append(case(f'seed-{seed}',edges,fields,[0,1],[2,3],2,pieces=32))
    rows.append(case('weak-contact',[(0,1,-1),(1,2,2),(0,3,1),(0,2,-1),(2,3,1),
                                     (2,4,F(1,8)),(3,4,F(1,4)),(2,5,F(-1,8)),(4,5,1)],
                     [1,-2,0,0,2,-1],[0,1],[2,3],3))
    return rows


def _side_table(row,sites,boundary,in_core,requested,times,sign):
    """Independent tensor-basis diagonalization of the two conditional trace factors."""
    size=1<<len(sites)
    x=np.arange(size)
    basis=[1-2*((x>>j)&1) for j in range(len(sites))]
    vmap={v:j for j,v in enumerate(sites)}
    core=set(row['private'])|set(boundary)
    blocks=[]
    for s in range(4):
        z={v:basis[j] for v,j in vmap.items()}
        z.update({v:1-2*((s>>j)&1) for j,v in enumerate(boundary)})
        h=np.zeros((size,size))
        for j,(a,b,w) in enumerate(row['edges']):
            if (a in core and b in core)==in_core:
                h[x,x]+=float(w)*(sign if j==0 else 1)*z[a]*z[b]
        for v,j in vmap.items():
            h[x,x^(1<<j)]+=float(row['fields'][v])
        blocks.append(np.linalg.eigh(h))
    result={}
    for b,q in requested:
        curves=[]
        for s in (0,1):
            a,u=blocks[s]
            v,w=blocks[s^b]
            gaps=(a[:,None]-v).ravel()
            co=((u.T@w[x^q])**2).ravel()/size
            curves.append(np.exp(1j*times[:,None]*gaps)@co)
        result[b,q]=np.asarray(curves)
    return result


def pack(mask,sites):
    return sum(((mask>>v)&1)<<j for j,v in enumerate(sites))


def audit(row,model,poly,report,refined):
    n=len(row['fields'])
    masks=[p for p in range(1,1<<n) if p.bit_count()<=row['k']]
    t=row['t']
    steps=row['pieces']
    nums,den,err,full=full_integer(n,row['edges'],row['fields'],t,row['k'],steps)
    times=np.linspace(0,float(t),steps+1)
    spec=screen.FullSpectrum(n,[(a,b,float(w)) for a,b,w in row['edges']],
                             list(map(float,row['fields'])),times)
    curves=spec.scores(masks,np.arange(steps+1))
    assert np.max(abs(nums.astype(float)/den-curves))<float(err)
    core,port=row['private'],row['boundary']
    ext=[v for v in range(n) if v not in model['layout']]
    keys=[(pack(p,port),pack(p,core),pack(p,ext)) for p in masks]
    left=set((b,q) for b,q,_ in keys)
    right=set((b,h) for b,_,h in keys)
    a=_side_table(row,core,port,True,left,times,1)
    c=_side_table(row,core,port,True,left,times,-1)
    r=_side_table(row,ext,port,False,right,times,1)
    qs,cells,rad,_,_=poly
    ix={q:i for i,q in enumerate(qs)}
    nodes=np.concatenate((cells[...,0],cells[-1:,...,-1]),axis=0).astype(float)/UNITS
    max_factor=max_node=max_contrast=0.
    grouped={(item['mask'],item['extra']):item for item in report['rows']}
    individual={p:(lo,hi,j) for p,lo,hi,j in refined['rows']}
    actual=[]
    endpoint_witness=None
    for col,(p,(b,q,h)) in enumerate(zip(masks,keys)):
        ds=a[b,q]-c[b,q]
        outer=r[b,h]
        factored=(ds*outer).mean(axis=0)
        max_factor=max(max_factor,float(np.max(abs(factored-curves[:,col]))))
        pos=ix[q|(b<<len(core))]
        contrast=(ds[0]-ds[1])/2
        direction=contrast.imag if b.bit_count()%2 else contrast.real
        max_node=max(max_node,float(np.max(abs(nodes[:,pos,0]-ds.mean(axis=0)))),
                     float(np.max(abs(nodes[:,pos,1]-direction))))
        for j,v in enumerate(abs(outer[0]-outer[1])/2):
            limit=_kappa(model,t*j/steps,b,h.bit_count(),'geometry')
            max_contrast=max(max_contrast,float(v)-float(limit))
        key=(p&sum(1<<v for v in model['layout']),bool(h))
        bound=grouped[key]
        _,lo,hi=full['bounds'][col]
        assert lo<=bound['upper'] and (h or bound['lower']<=hi)
        alpha=F(24,25)**(2*p.bit_count())
        signed=np.abs(curves[:,col])*float(alpha)
        assert signed.max()<=bound['upper']/UNITS+2e-13
        if not h:
            j=bound['tick']
            assert bound['lower']<=UNITS*alpha*(F(abs(int(nums[j,col])),den)+err)
        lo2,hi2,j=individual[p]
        assert lo2<=hi and lo<=hi2
        assert lo2<=UNITS*alpha*(F(abs(int(nums[j,col])),den)+err)
        assert signed.max()<=hi2/UNITS+2e-13
        if row['name']=='dynamic-fork' and p==33:
            endpoint_witness=int(UNITS*alpha*(F(abs(int(nums[-1,col])),den)-err))
        actual.append((float(signed.max()),p))
    assert max_factor<2e-13 and max_node<rad/UNITS+2e-13 and max_contrast<2e-13
    best_lo=max(v[1] for v in full['bounds'])
    winners=[p for p,lo,hi in full['bounds'] if hi>=best_lo]
    if report['unique'] is not None:
        assert report['unique'] in winners
    return dict(entries=len(masks)*(steps+1),integerPeak=[full['lower'],full['upper']],
                integerSurvivors=winners,gridPeak=max(actual)[0],gridMask=max(actual)[1],
                maxFactorError=max_factor,maxPolynomialNodeError=max_node,
                maxPositiveContrastExcess=max_contrast,endpoint33Lower=endpoint_witness)


def solve(row):
    model=prepare(*inputs(row))
    poly=core_controls(model,row['t'],row['pieces'])
    reports={mode:rank(model,row['t'],poly,mode) for mode in ('unrestricted','contacts','geometry')}
    return model,poly,reports


def compact(row):
    return {k:v for k,v in row.items() if k!='rows'}


def large_examples(small):
    n=4096
    rows=[]
    for original in small[:2]:
        # Two internally disjoint arms, 2045 exterior spins apiece. Equal boundary colors.
        edges=original['edges'][:6]
        for arm in (list(range(6,n,2)),list(range(7,n,2))):
            chain=[4]+arm+[5]
            edges.extend((a,b,1 if i%3 else -2) for i,(a,b) in enumerate(zip(chain,chain[1:])))
        if original['name']=='universal-rank':
            edges.append((6,10,1))  # odd cycle in the exterior
        g=original['fields'][:6]+[(-1)**j*(1+j%3) for j in range(6,n)]
        rows.append(case(original['name']+'-4096',edges,g,list(range(4)),[4,5],original['k']))
    # Seven weak internal bridges and strong boundary contacts, with a cyclic dynamic bath.
    edges=WEDGE+[(1,3,1),(10,2,1)]+[(j,j+1,F(1,4)) for j in range(3,10)]
    edges.extend((j-1,j,1) for j in range(11,n))
    edges.extend((j,j+2,-1) for j in range(11,n-2,4))
    g=[0,0,0]+[1+j%3 for j in range(3,n)]
    rows.append(case('weak-bridges-4096',edges,g,[0],[1,2],2))
    results=[]
    for row in rows:
        model,_,r=solve(row)
        results.append(dict(name=row['name'],probes=sum(comb(n,j) for j in range(1,row['k']+1)),
                            coreClasses=len(r['geometry']['rows']),parityDistances=model['parityDistances'],
                            bridges=model['bridges'],modes={k:compact(v) for k,v in r.items()}))
    assert results[0]['modes']['unrestricted']['unique']==10
    assert results[1]['modes']['unrestricted']['unique'] is None and results[1]['modes']['geometry']['unique']==5
    last=results[-1]['modes']
    assert len(results[-1]['bridges'])==7 and last['geometry']['upper']<UNITS//100<last['contacts']['upper']
    return results


def timed(row):
    """Same decision task: return a provably unique mask on the seven-site noncommuting graph."""
    def core():
        m=prepare(*inputs(row))
        r=rank(m,row['t'],core_controls(m,row['t'],32))
        return r['unique']
    def full(method):
        interval=method(len(row['fields']),row['edges'],row['fields'],row['t'],row['k'],32)[-1]
        winners=[p for p,lo,hi in interval['bounds'] if hi>=interval['lower']]
        return winners[0] if len(winners)==1 else None
    def split():
        m=prepare(*inputs(row))
        r=refine(*inputs(row),row['t'],core_controls(m,row['t'],32))
        return r['survivors'][0] if len(r['survivors'])==1 else None
    methods=dict(core=core,twoSides=split,fullTaylor=lambda:full(full_integer),fullReused=lambda:full(full_reused))
    samples={key:[] for key in methods}
    for fn in methods.values():
        assert fn()==5
    for j in range(8):
        order=list(methods)
        order=order[j%4:]+order[:j%4]
        for key in order if j<4 else reversed(order):
            start=perf_counter()
            value=methods[key]()
            samples[key].append(1000*(perf_counter()-start))
            assert value==5
    return dict(steps=32,ms=samples,medianMs={key:median(v) for key,v in samples.items()})


def bridge_check():
    pairs=[(i,j) for j in range(5) for i in range(j)]
    for mask in range(1<<len(pairs)):
        adj={i:{} for i in range(5)}
        for j,(a,b) in enumerate(pairs):
            if mask&(1<<j):
                adj[a][b]=adj[b][a]=j+1
        def joined(omit):
            seen={0}
            active=[0]
            while active:
                for v,w in adj[active.pop()].items():
                    if w!=omit and v not in seen:
                        active.append(v)
                        seen.add(v)
            return 4 in seen
        expected=[j+1 for j,(a,b) in enumerate(pairs)
                  if a!=0 and b!=4 and mask&(1<<j) and joined(None) and not joined(j+1)]
        assert _bridges_between(adj,0,4)==expected
    return 1<<len(pairs)


def run():
    cases=examples()
    rows=[]
    for row in cases:
        m,poly,r=solve(row)
        cert=r['geometry']
        refined=refine(*inputs(row),row['t'],poly)
        check=audit(row,m,poly,cert,refined)
        cycle=ring_order(m['n'],row['edges'])
        blind=cycle is not None and ring_budget_bound(m['n'],row['k'])==0
        tie=None
        if len(refined['survivors'])==2 and max(refined['leftDimension'],refined['rightDimension'])<=4:
            tie=prove_tie(*inputs(row),*refined['survivors'])
        rows.append(dict(case=row,certificate=cert,twoSides=refined,exactZeroByRing=blind,
                         tieSign=tie,baselines={k:compact(r[k]) for k in ('unrestricted','contacts')},audit=check))
    by={r['case']['name']:r for r in rows}
    assert by['old-square']['audit']['integerPeak'][0]>UNITS
    assert by['odd']['certificate']['upper']==by['static-fork']['certificate']['upper']==0
    assert by['even']['audit']['integerPeak'][0]>1.5*UNITS
    assert by['dynamic-fork']['audit']['integerPeak'][0]>UNITS//4
    assert by['dynamic-fork']['audit']['endpoint33Lower']>UNITS//4
    assert [by[f'seed-{i}']['tieSign'] for i in (5612,5617,5619)]==[1,1,-1]
    frozen=by['5301-frozen-4-7']
    assert frozen['twoSides']['survivors']==[35,67]
    sw={5:6,6:5}
    swapped=[(sw.get(a,a),sw.get(b,b),w) for a,b,w in TARGET]
    signature=lambda es:sorted((min(a,b),max(a,b),w) for a,b,w in es)
    assert swapped[0]==TARGET[0] and signature(swapped)==signature(TARGET)
    assert frozen['case']['fields'][5]==frozen['case']['fields'][6]
    return dict(units=UNITS,small=rows,large=large_examples(cases),ring=ring_checks(),bridgeGraphs=bridge_check())


def serial(obj):
    return json.loads(json.dumps(obj,default=lambda x:str(x) if isinstance(x,F) else x))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    opt=parser.parse_args()
    results=serial(run())
    if opt.verify:
        data=json.loads(DATA.read_text(encoding='utf8'))
        for fresh,saved in zip(results['small'],data['results']['small'],strict=True):
            for key in ('gridPeak','maxFactorError','maxPolynomialNodeError','maxPositiveContrastExcess'):
                assert abs(fresh['audit'].pop(key)-saved['audit'].pop(key))<3e-13
            fresh['audit'].pop('gridMask')
            saved['audit'].pop('gridMask')  # float ties may be platform dependent
        for fresh,saved in zip(results['ring']['rows'],data['results']['ring']['rows'],strict=True):
            for key in ('maxError','nonalternatingMax'):
                assert abs(fresh.pop(key)-saved.pop(key))<2e-13
        assert results==data['results']
        for timing in [data['timing'],*data['ringTiming']]:
            assert timing['medianMs']=={k:median(v) for k,v in timing['ms'].items()}
        print('Verified all two-boundary certificates, independent full models, and timing medians.')
    else:
        timing=timed(examples()[1])
        data=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,
                                   cpu=platform.processor(),blasThreads=1),results=results,timing=timing,
                  ringTiming=ring_benchmark(results['ring']['rows']))
        DATA.write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
        print('Wrote',DATA.name)
