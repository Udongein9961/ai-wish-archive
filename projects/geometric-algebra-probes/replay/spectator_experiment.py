"""Rebuild the spectator reduction experiments, or use --verify to check the saved evidence."""
import argparse
import json
import platform
from collections import Counter
from fractions import Fraction as F
from math import ceil, comb, gcd
from pathlib import Path
from random import Random
from statistics import median
from time import perf_counter

from local_field_experiment import FIELDS, TARGET, TRIANGLES  # sets single-thread BLAS
import numpy as np

from local_field_certificate import UNITS, conditional_gap, envelope, moments24
from probe_certificate import fixed_grid
from spectator_probes import (_phase_grid, pack, rank_certificate, split_at, static_batch_grid,
                              static_histogram, static_probe)


DATA=Path(__file__).with_name('spectator-results.json')
SQUARE=[(0,1,1),(1,2,-1),(2,3,1),(3,0,1)]
WINDOW=F(3,4)


def operator(n,edges,g,linear=()):
    z=np.arange(1<<n)
    diag=np.zeros_like(z)
    for a,b,w in edges:
        diag+=w*(1-2*(((z>>a)^(z>>b))&1))
    for a,w in linear:
        diag+=w*(1-2*((z>>a)&1))
    h=np.diag(diag)
    for a,w in enumerate(g):
        h[z,z^(1<<a)]+=w
    return h


def moments_and_curves(n,edges,g,linear=()):
    """Exact nested commutators and an independent dense spectral trace for each X mask."""
    h=operator(n,edges,g,linear)
    d=len(h)
    z=np.arange(d)
    delta=np.diag(h)[:,None]-np.diag(h)
    flips=[(z^(1<<i),w) for i,w in enumerate(g) if w]
    mass=sum(abs(w) for _,_,w in edges)+sum(map(abs,g))+sum(abs(w) for _,w in linear)
    assert d*(2*mass)**6<2**62
    ev,v=np.linalg.eigh(h.astype(float))
    times=np.array([0,.125,.375,.75,1.])
    cosines=np.cos(times[:,None]*(ev[:,None]-ev).ravel())
    mu=[]
    curves=[]
    identity=np.eye(d,dtype=np.int64)
    for p in range(d):
        m=identity[z^p]
        norms=[1]
        for _ in range(3):
            following=delta*m
            for flip,w in flips:
                following+=w*(m[flip]-m[:,flip])
            m=following
            total=int((m*m).sum())
            assert total%d==0
            norms.append(total//d)
        mu.append(norms)
        curves.append(cosines@((v.T@v[z^p])**2).ravel()/d)
    return mu,np.array(curves)


def exact_factor_check():
    rows=[]
    # Cycles, strong transverse fields, and a case whose portal is on the target edge.
    for portal,n,core,ext,g in [
        (3,7,SQUARE,[(3,4,1),(4,5,-1),(5,6,1),(6,3,2),(4,6,-1)],[1,-1,2,0,2,-1,1]),
        (0,6,SQUARE,[(0,4,-2),(4,5,1),(5,0,1)],[0,1,-1,2,-2,1])]:
        edges=core+ext
        verts,inside,outside=split_at(n,edges,g,portal)
        tail=[v for v in range(n) if v not in verts]
        extidx={v:i for i,v in enumerate(tail)}
        zz=[(extidx[a],extidx[b],w) for a,b,w in outside if portal not in (a,b)]
        lon=[(extidx[b if a==portal else a],w) for a,b,w in outside if portal in (a,b)]
        mext,cext=moments_and_curves(len(tail),zz,[g[v] for v in tail],lon)
        error=0.
        for sign in (1,-1):
            def flipped(e):
                return [(a,b,w if j else w*sign) for j,(a,b,w) in enumerate(e)]
            ma,ca=moments_and_curves(n,flipped(edges),g)
            mc,cc=moments_and_curves(len(verts),flipped(inside),[g[v] for v in verts])
            for p in range(1<<n):
                q=pack(p,verts)
                s=pack(p,tail)^(((1<<len(tail))-1) if p&(1<<portal) else 0)
                for j in (1,2,3):
                    assert ma[p][j]==sum(comb(2*j,2*i)*mc[q][i]*mext[s][j-i] for i in range(j+1))
                error=max(error,float(max(abs(ca[p]-cc[q]*cext[s]))))
        assert error<1e-13
        rows.append(dict(n=n,portal=portal,edges=edges,fields=g,integerEqualities=2*(1<<n)*3,
                         spectralEntries=2*(1<<n)*5,maxSpectralDifference=error))
    return rows


def histogram_check():
    rng=Random(16119)
    cases=0
    for n in range(3,9):
        edges=[(a,b,F(rng.choice([-3,-2,1,2,3]),rng.choice([1,2]))) for b in range(n)
               for a in range(b) if a==b-1 or rng.random()<.42]
        for p in range(1<<n):
            scale,hist=static_histogram(edges,p)
            cut=[(a,b,int(w*scale)) for a,b,w in edges if ((p>>a)^(p>>b))&1]
            brute=Counter(sum(w*(1-2*(((z>>a)^(z>>b))&1)) for a,b,w in cut) for z in range(1<<n))
            div=gcd(*brute.values())
            assert hist=={e:c//div for e,c in brute.items()}
            if p%11==0:
                bounds,m2,m4,caps=_phase_grid(edges,p,WINDOW,8)
                total=sum(brute.values())
                for degree,mu in [(2,m2),(4,m4)]:
                    assert mu==sum(c*F(2*e,scale)**degree for e,c in brute.items())/total
                for j,(lo,hi) in enumerate(bounds):
                    f=sum(c*np.cos(float(2*WINDOW*j*e/(8*scale))) for e,c in brute.items())/total
                    assert lo/2**60-2e-14<=f<=hi/2**60+2e-14
                    if j<8:
                        halfway=sum(c*np.cos(float(WINDOW*(2*j+1)*e/(8*scale))) for e,c in brute.items())/total
                        assert abs(halfway)<=caps[j]/2**60+2e-14
            cases+=1
    return cases


def chain(n):
    return SQUARE+[(i-1,i,1) for i in range(4,n)],[F(1,2),F(-3,4),1]+[0]*(n-3)


def enumerate_probe(n,edges,g,p,cut_first,count,reuse_step=False):
    # A stronger conventional baseline drops all spectator-only edges commuting with P.
    if cut_first:
        edges=[(a,b,w) for a,b,w in edges if g[a] or g[b] or ((p>>a)^(p>>b))&1]
        assert edges[0][:2]==(0,1)  # this benchmark always retains its target
        vertices=sorted({v for a,b,_ in edges for v in (a,b)}|{v for v,x in enumerate(g) if x})
        index={v:i for i,v in enumerate(vertices)}
        g=[g[v] for v in vertices]
        edges=[(index[a],index[b],w) for a,b,w in edges]
        q=pack(p,vertices)
        n=len(g)
    else:
        q=p
    centers,rad,_=conditional_gap(n,edges,g,[i for i,v in enumerate(g) if v],WINDOW,count,[q],
                                  reuse_step=reuse_step)
    window=envelope(centers,rad,1,0,0,WINDOW,[p],[moments24(edges,g,q)],count)
    return centers,rad,window


def fixed_probe_cases(timing):
    rows=[]
    for n in [6,8,10,12,14,64,1024,4096]:
        edges,g=chain(n)
        p=21  # {0,2,4} remains at the same physical sites for every chain
        count=32
        methods=dict(portal=lambda:static_probe(n,edges,g,3,p,WINDOW,count),
                     cutFirst=lambda:enumerate_probe(n,edges,g,p,True,count),
                     portalReused=lambda:static_probe(n,edges,g,3,p,WINDOW,count,True),
                     cutFirstReused=lambda:enumerate_probe(n,edges,g,p,True,count,True))
        if n<=14:
            methods['enumeration']=lambda:enumerate_probe(n,edges,g,p,False,count)
            methods['enumerationReused']=lambda:enumerate_probe(n,edges,g,p,False,count,True)
        values={key:fn() for key,fn in methods.items()}
        ref,ref_rad,_=values['cutFirst']
        endpoints={}
        for key,(centers,rad,win) in values.items():
            assert int(np.max(abs(centers-ref)))<=UNITS*(rad+ref_rad)
            assert win['upper']-win['lower']<UNITS//1000
            endpoints[key]=[win['lower'],win['upper']]
        assert max(v[0] for v in endpoints.values())<=min(v[1] for v in endpoints.values())
        row=dict(n=n,mask=p,count=count,peakBounds=endpoints)
        if timing:
            samples={key:[] for key in methods}
            for i in range(6):
                order=list(methods)
                j=i%len(order)
                order=order[j:]+order[:j]
                for key in (order if i<3 else reversed(order)):
                    start=perf_counter()
                    _,_,win=methods[key]()
                    samples[key].append(1000*(perf_counter()-start))
                    assert endpoints[key]==[win['lower'],win['upper']]
            row.update(ms=samples,medianMs={k:median(v) for k,v in samples.items()})
        rows.append(row)
    return rows


def large_instance(n,hot):
    edges=TARGET+[(7,8,1)]+[(j-1,j,(-1)**j) for j in range(9,n)]
    edges.extend((j,j+3,-2) for j in range(9,n-3,4))
    g=list(FIELDS)+[hot]+[(-1)**j*(1+j%3) for j in range(9,n)]
    return edges,g


def batch_tests(timing):
    rows=[]
    for n,kind in [(8,'cycle'),(8,'path'),(10,'path'),(12,'path')]:
        edges,g=chain(n)
        if kind=='cycle':
            edges.append((3,6,-1))
        masks=[p for p in range(1,1<<n) if p.bit_count()<=3]
        count=24
        methods=dict(walsh=lambda:conditional_gap(n,edges,g,[0,1,2],WINDOW,count,masks),
                     reduced=lambda:static_batch_grid(n,edges,g,3,masks,WINDOW,count))
        a,ra,_=methods['walsh']()
        b,rb,stats=methods['reduced']()
        diff=int(abs(a-b).max())
        assert diff<=(ra+rb)*UNITS and max(ra,rb)<F(1,10**8)
        row=dict(n=n,kind=kind,probes=len(masks),nodes=count+1,**stats,maxDifferencePico=diff,
                 walshRadius=str(ra),reducedRadius=str(rb))
        if timing:
            samples={k:[] for k in methods}
            for j in range(6):
                for k in (methods if j%2==0 else reversed(methods)):
                    start=perf_counter()
                    methods[k]()
                    samples[k].append(1000*(perf_counter()-start))
            row.update(ms=samples,medianMs={k:median(v) for k,v in samples.items()})
        rows.append(row)
    return rows


def star_cases():
    rows=[]
    for n,count in [(8,32),(12,32),(32,32),(128,32),(512,32),(4096,32),(4096,512)]:
        edges=SQUARE+[(3,4,1)]+[(4,v,(-1)**v) for v in range(5,n)]
        g=[F(1,2),F(-3,4),1]+[0]*(n-3)
        samples,rad,win=static_probe(n,edges,g,3,21,WINDOW,count)
        if n<=12:
            a,ra,baseline=enumerate_probe(n,edges,g,21,False,count)
            assert int(abs(samples-a).max())<=(ra+rad)*UNITS
            assert win['lower']<=baseline['upper'] and baseline['lower']<=win['upper']
        rows.append(dict(n=n,count=count,lower=win['lower'],upper=win['upper'],
                         momentOnlyUpper=win['momentOnlyUpper']))
    assert rows[-1]['lower']>0 and rows[-1]['upper']<300000
    return rows


def ranking():
    n=4096
    results=[]
    for field in (0,F(1,16)):
        edges,g=large_instance(n,field)
        out=rank_certificate(n,edges,g,8,3,WINDOW,[1,2,3])
        assert out['core']==list(range(9)) and out['coreSurvivors']==[35,67]
        assert 0<out['upper']<UNITS//100 and out['sameOptimumAndArgmax']==(field==0)
        compact=out['compact']
        assert set(compact['possiblePeakTicks'])=={'35','67'}
        assert not any(v in (5,6) for a,b,_ in edges[len(TARGET):] for v in (a,b))
        swap=lambda v:6 if v==5 else 5 if v==6 else v
        assert all(g[v]==g[swap(v)] for v in range(9))
        def signature(e):
            return sorted((min(a,b),max(a,b),w) for a,b,w in e)
        assert signature(TARGET)==signature([(swap(a),swap(b),w) for a,b,w in TARGET])
        results.append(dict(n=n,portal=8,portalField=str(field),**out))
    assert results[0]['compact']==results[1]['compact']
    return results


def failures():
    cycle=[(0,1,1),(1,2,1),(2,3,1),(3,0,1)]
    scale,law=static_histogram(cycle,5)
    assert scale==1 and law=={-4:1,0:6,4:1}
    def at_quarter_pi(edges):
        scale,h=static_histogram(edges,5)
        assert scale==1
        return F(sum((1,0,-1,0)[e%4]*c for e,c in h.items()),sum(h.values()))
    flipped=lambda es:[(a,b,-w if j==0 else w) for j,(a,b,w) in enumerate(es)]
    gap=lambda es:at_quarter_pi(es)-at_quarter_pi(flipped(es))
    assert gap(cycle[:2])==0 and gap(cycle)==2
    assert not split_at(4,cycle,[0]*4,0)[2]
    # Hot portal and dynamic exterior. Small integer step certificate at exactly t=1.
    c,r,_=conditional_gap(6,TRIANGLES,[0,0,1,1,0,0],[2,3],F(1),64,[26])
    lo=int((abs(int(c[-1,0]))-r*UNITS)*F(24,25)**6)
    assert lo>UNITS//100
    return dict(cycleEnergyLaw={str(k):v for k,v in law.items()},twoPortalReadout=str(2*F(24,25)**4),
                coreTwoPortalGap=0,hotPortalWitness=dict(mask=26,time=1,readoutLower=lo))


def weak_portal_checks():
    count=32
    masks=[p for p in range(1,64) if p.bit_count()<=3]
    minus=[(a,b,-w if j==0 else w) for j,(a,b,w) in enumerate(TRIANGLES)]
    def signed(gate):
        fields=[1,-1,gate,F(3,4),1,F(-1,2)]
        a,d,e,_=fixed_grid(6,TRIANGLES,fields,WINDOW,count)
        b,d2,f,_=fixed_grid(6,minus,fields,WINDOW,count)
        assert d==d2
        return a[:,masks].astype(object)-b[:,masks].astype(object),d,e+f
    frozen,d,rad=signed(0)
    rows=[]
    for field in [F(1,16),F(1,4)]:
        hot,den,err=signed(field)
        assert d==den
        delta=abs(hot-frozen)
        for j in range(1,count+1):
            # The t=0 difference is exactly zero since both propagators are identities.
            assert F(int(delta[j].max()),den)+err+rad<=4*(WINDOW*j/count*field)**2
        rows.append(dict(field=str(field),integerEntries=len(masks)*(count+1),
                         gridDifferenceUpperPico=ceil(UNITS*(F(int(delta.max()),d)+rad+err))))
    return rows


def two_portal_check():
    """Test the conditional, generally complex factors with two frozen boundary spins."""
    left=[(0,1,-1),(1,2,2),(0,3,1),(0,2,-1),(2,3,1)]
    right=[(3,4,-1),(2,4,2),(2,5,-1),(4,5,1)]
    fields=[1,-2,0,0,1,2]
    times=[0,.125,.375,.75,1.]
    boundary=[2,3]
    def table(edges,sites):
        ident=np.eye(1<<len(sites),dtype=np.int64)
        states=np.arange(len(ident))
        blocks=[]
        evolutions=[]
        for s in range(4):
            z={v:1-2*((s>>j)&1) for j,v in enumerate(boundary)}
            zz=[]
            longitudinal=[]
            scalar=0
            for a,b,w in edges:
                if a in z and b in z:
                    scalar+=w*z[a]*z[b]
                elif a in z or b in z:
                    u,v=(a,b) if a in z else (b,a)
                    longitudinal.append((sites.index(v),w*z[u]))
                else:
                    zz.append((sites.index(a),sites.index(b),w))
            h=operator(len(sites),zz,[fields[v] for v in sites],longitudinal)+scalar*ident
            blocks.append(h)
            ev,v=np.linalg.eigh(h.astype(float))
            evolutions.append([(v*np.exp(-1j*t*ev))@v.T for t in times])
        values={}
        for s in range(4):
            for sb in range(4):
                for q in range(len(ident)):
                    p=ident[states^q]
                    m=p
                    derivatives=[]
                    for k in range(7):
                        # Store the unnormalized numerator to preserve exact integer arithmetic.
                        derivatives.append(int((m*p).sum()))
                        if k<6:
                            m=blocks[s]@m-m@blocks[s^sb]
                    curve=np.array([np.trace(u.conj().T@p@v@p)/len(p)
                                    for u,v in zip(evolutions[s],evolutions[s^sb])])
                    values[s,sb,q]=derivatives,curve
        return values
    error=imag=0.
    right_table=table(right,[4,5])
    for sign in (1,-1):
        le=[(a,b,w*(sign if j==0 else 1)) for j,(a,b,w) in enumerate(left)]
        full,curves=moments_and_curves(6,le+right,fields)
        left_table=table(le,[0,1])
        for p in range(64):
            b=pack(p,boundary)
            deriv=[0]*7
            curve=np.zeros(len(times),dtype=complex)
            for s in range(4):
                dl,cl=left_table[s,b,pack(p,[0,1])]
                dr,cr=right_table[s,b,pack(p,[4,5])]
                assert np.max(abs(cl-left_table[s^3,b,pack(p,[0,1])][1]))<1e-13
                assert np.max(abs(cr-right_table[s^3,b,pack(p,[4,5])][1]))<1e-13
                for k in range(7):
                    deriv[k]+=sum(comb(k,j)*dl[j]*dr[k-j] for j in range(k+1))
                curve+=cl*cr/4
                imag=max(imag,float(max(abs(cl.imag))),float(max(abs(cr.imag))))
            assert all(deriv[k]==64*(0 if k%2 else full[p][k//2]) for k in range(7))
            error=max(error,float(max(abs(curve-curves[p]))))
    assert error<1e-13 and imag>.01
    return dict(left=left,right=right,fields=fields,boundary=boundary,coefficientChecks=2*64*7,
                spectralEntries=2*64*len(times),maxSpectralDifference=error,maxImaginaryFactor=imag)


def run(timing):
    return dict(units=UNITS,integerPhaseLaws=histogram_check(),factorChecks=exact_factor_check(),
                failures=failures(),champions=ranking(),chain=fixed_probe_cases(timing),
                batches=batch_tests(timing),stars=star_cases(),weakPortal=weak_portal_checks(),
                twoPortal=two_portal_check())


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    data=run(not args.verify)
    if args.verify:
        saved=json.loads(DATA.read_text(encoding='utf8'))['results']
        for row in saved['chain']+saved['batches']:
            assert row.pop('medianMs')=={k:median(v) for k,v in row.pop('ms').items()}
        for cur,old in zip(data['factorChecks'],saved['factorChecks'],strict=True):
            assert abs(cur.pop('maxSpectralDifference')-old.pop('maxSpectralDifference'))<1e-13
        for key in ('maxSpectralDifference','maxImaginaryFactor'):
            assert abs(data['twoPortal'].pop(key)-saved['twoPortal'].pop(key))<1e-13
        assert json.loads(json.dumps(data))==saved
        print('Verified spectator identities, counterexamples, full-window bounds and saved timing medians.')
    else:
        DATA.write_text(json.dumps(dict(python=platform.python_version(),numpy=np.__version__,
                                        cpu=platform.processor(),blasThreads=1,results=data),
                                   separators=(',',':'))+'\n',encoding='utf8')
        print('Wrote',DATA.name)
