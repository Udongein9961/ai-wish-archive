"""Reproduce mixed-power, synchronized-window and full-model audits for two Ising leaves."""
import argparse
import heapq
import json
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, factorial, floor
from pathlib import Path
from random import Random
from statistics import median
from time import perf_counter_ns

from local_field_experiment import full_integer, full_reused, screen
from local_field_certificate import conditional_gap, moments24, envelope
from branch_order import order
from ring_experiment import spin_moments
from two_leaf_orders import frontier,separated_leaf_frontier
from two_leaf_window import ALPHA,T,UNITS,arc_controls,diagonal_crossing,time_crossing,window
import numpy as np


DATA=Path(__file__).with_name('two-leaf-results.json')
SQUARE=[(j,(j+1)%4,1) for j in range(4)]
FIELDS=[0,1,0,1,0,0]
LEAVES=[16,32,48]


def physical_frontier(n,roots,active,probe,leaf_fields):
    """Independent lexicographic heap over physical Pauli labels and flux parity."""
    width=n+2
    flag=1<<(2*width)
    goal=probe^flag
    terms=[((1<<j)|(1<<((j+1)%n)),0,flag if j==0 else 0,0) for j in range(n)]
    terms.extend((0,1<<j,0,0) for j in range(width) if ((active|(leaf_fields<<n))>>j)&1)
    terms.extend(((1<<r)|(1<<(n+s)),0,0,s+1) for s,r in enumerate(roots))
    terms=[(z,x,(z<<width)^x^f,k) for z,x,f,k in terms]
    heap=[(0,0,probe)]
    best={}
    waiting={(0,0,probe)}
    result=[]
    while heap:
        a,b,state=heapq.heappop(heap)
        waiting.remove((a,b,state))
        if b>=best.get(state,b+1) or b>=best.get(goal,b+1):
            continue
        best[state]=b
        if state==goal:
            result.append((a,b))
            if not b:
                break
            continue
        for z,x,flip,k in terms:
            if ((state&z).bit_count()^((state>>width)&x).bit_count())&1:
                dest=state^flip
                nb=b+(k==2)
                label=(a+(k==1),nb,dest)
                if nb<best.get(dest,nb+1) and label not in waiting:
                    heapq.heappush(heap,label)
                    waiting.add(label)
    return result


def axis(n,r,a,p,leaf_fields,which):
    bit=(p>>(n+which))&1
    mask=(p% (1<<n))|(bit<<n)
    return order(n,r,a,mask,(leaf_fields>>which)&1)


def first_time(n,roots,active,probe,leaf_fields,powers):
    """Meet halfway on shortest physical Pauli walks; all nonzero amplitudes are set to +1."""
    width=n+2
    flag=1<<(2*width)
    pa,pb=powers
    terms=[((1<<j)|(1<<((j+1)%n)),0,flag if j==0 else 0,0,0) for j in range(n)]
    terms.extend((0,1<<j,0,0,0) for j in range(width) if ((active|(leaf_fields<<n))>>j)&1)
    terms.extend(((1<<r)|(1<<(n+s)),0,0,int(s==0),int(s==1)) for s,r in enumerate(roots))
    terms=[(z,x,(z<<width)^x^f,da,db) for z,x,f,da,db in terms]
    wave={(probe,0,0):1}
    visited=set(wave)
    d=0
    while wave:
        ways=sum(v*wave.get((state^flag,pa-a,pb-b),0) for (state,a,b),v in wave.items())
        if ways:
            m=2*d
            coeff=F((-1)**(d+n)*2**(m+1)*ways,factorial(m))
            return dict(bidegree=powers,timeDegree=m,paths=str(ways),coefficient=str(coeff))
        after=Counter()
        for (state,a,b),v in wave.items():
            for z,x,flip,da,db in terms:
                if a+da>pa or b+db>pb:
                    continue
                if ((state&z).bit_count()^((state>>width)&x).bit_count())&1:
                    label=(state^flip,a+da,b+db)
                    if label not in visited:
                        after[label]+=v
        visited.update(after)
        wave=after
        d+=1
    return None


def spin_coefficient(args,powers,depth):
    """Exact signed norm-square moments; independent of flux-path counting and pruning."""
    n,rs,active,p,lg=args
    width=n+2
    terms=[((1<<j)|(1<<((j+1)%n)),0,int(j==0),0,0) for j in range(n)]
    terms += [(0,1<<j,0,0,0) for j in range(width) if ((active|(lg<<n))>>j)&1]
    terms += [((1<<r)|(1<<(n+s)),0,0,int(s==0),int(s==1)) for s,r in enumerate(rs)]
    pa,pb=powers
    rows=[]
    for sign in (1,-1):
        @lru_cache(None)
        def outgoing(label):
            z,x=divmod(label,1<<width)
            transitions=[]
            for u,v,target,da,db in terms:
                l,r=(u&x).bit_count()%2,(v&z).bit_count()%2
                if l!=r:
                    transitions.append((((z^u)<<width)|(x^v),da,db,2*(r-l)*(sign if target else 1)))
            return transitions
        state={(p,0,0):1}
        moments=[]
        for _ in range(depth):
            nxt=Counter()
            for (label,a,b),value in state.items():
                for dest,da,db,w in outgoing(label):
                    if a+da<=pa and b+db<=pb:
                        nxt[dest,a+da,b+db]+=value*w
            state={k:v for k,v in nxt.items() if v}
            moments.append(sum(v*state.get((label,pa-a,pb-b),0) for (label,a,b),v in state.items()))
        rows.append(moments)
    nonzero=[(2*j,str(F((-1)**j*(u-v),factorial(2*j)))) for j,(u,v) in enumerate(zip(*rows),1) if u!=v]
    return nonzero[0] if nonzero else None


def structural():
    examples=[(4,(1,3),10,48,0),(4,(0,2),13,48,3),(6,(0,2),61,1,3),
              (6,(1,4),54,192,3),(4,(0,1),15,1,0)]
    counts=Counter()
    explicit=[]
    def check(args,save=False):
        n,rs,a,p,lg=args
        f=frontier(*args)
        assert f==physical_frontier(*args),(args,f)
        for i in (0,1):
            q=axis(n,rs[i],a,p,lg,i)
            pure=[x[i] for x in f if x[1-i]==0]
            assert pure==([] if q is None else [q])
        counts[str(n)]+=1
        if save:
            explicit.append(dict(n=n,roots=rs,active=a,probe=p,leafFields=lg,frontier=f))
    for v in examples:
        check(v,True)
    for n,total in [(3,16),(4,110),(5,24),(6,12)]:
        rng=Random(8420+n)
        for _ in range(total):
            check((n,tuple(rng.sample(range(n),2)),rng.randrange(1<<n),
                   rng.randrange(1<<(n+2)),rng.randrange(4)))
    # Small square with active interior spins and static leaves: all probe masks.
    for p in range(64):
        check((4,(1,3),10,p,0))
    assert explicit[1]['frontier']==[(0,4),(2,2),(4,0)]
    assert explicit[2]['frontier']==[(0,6),(4,4),(6,0)]
    for row,args in zip(explicit[:3],examples[:3]):
        row['leadingTimes']=[first_time(*args,pair) for pair in row['frontier']]
        assert all(row['leadingTimes'])
        for entry in row['leadingTimes']:
            degree=entry['timeDegree']
            assert spin_coefficient(args,entry['bidegree'],degree//2)==(degree,entry['coefficient'])
    assert explicit[0]['leadingTimes'][0]['coefficient']=='128/2025'
    return dict(queriesByRingSize=dict(counts),examples=explicit)


def split_checks():
    count=0
    for n in range(4,11):
        # Test all arc lengths and root offsets on small rings, including odd arcs.
        for L in range(2,n-1):
            for d in range(1,L):
                for e in range(1,n-L):
                    rs=(d,L+e)
                    active=((1<<n)-1)^1^(1<<L)
                    expected=separated_leaf_frontier((L,n-L),(d,e))
                    for leaf_fields in (0,3):
                        assert expected==frontier(n,rs,active,3<<n,leaf_fields)
                        count+=1
    return dict(checks=count,largeExample=separated_leaf_frontier((64,128),(1,4)))


def edges(a,b):
    return SQUARE+[(1,4,a),(3,5,b)]


def closed(h,w,t):
    u,v=np.hypot(1,h+w),np.hypot(1,h-w)
    return np.cos(u*t)*np.cos(v*t)+(1+h*h-w*w)/(u*v)*np.sin(u*t)*np.sin(v*t)


def measurements():
    rows=[]
    for a,b in [(0,1),(1,0),(F(1,8),F(1,8)),(F(1,4),F(1,4)),
                (F(1,2),F(1,2)),(1,1),(1,2),(F(1,8),F(29,8))]:
        a,b=F(a),F(b)
        cert=window(a,b)
        spec_t=np.linspace(0,float(T),65)
        spec=screen.FullSpectrum(6,edges(float(a),float(b)),FIELDS,spec_t)
        actual=spec.scores(LEAVES,np.arange(len(spec_t)))
        ca=closed(2,float(a),spec_t)-closed(0,float(a),spec_t)
        cb=closed(2,float(b),spec_t)-closed(0,float(b),spec_t)
        theory=np.zeros_like(actual)
        theory[:,2]=ca*cb/2
        error=float(np.max(abs(actual-theory)))
        assert error<1e-12
        # Independent full Hilbert-space integer propagation, all <=2-spin probes.
        nums,den,radius,full=full_integer(6,edges(a,b),FIELDS,T,2,128)
        masks=[p for p in range(1,64) if p.bit_count()<=2]
        sub=nums[::2,[masks.index(p) for p in LEAVES]]
        assert np.max(abs(np.array(sub,dtype=float)/den-actual))<=float(radius)+1e-13
        leaf_row=next(row for row in full['bounds'] if row[0]==48)
        assert max(leaf_row[1],cert['lower'])<=min(leaf_row[2],cert['upper'])
        margin=F(cert['lower']-UNITS//100,UNITS)
        rows.append(dict(a=str(a),b=str(b),leafWindow=cert,fullLeafInterval=leaf_row[1:],
                         unrestrictedBest=[full['lower'],full['upper']],unrestrictedWitness=full['witness'],
                         spectralDifference=error,comparedSpectralValues=actual.size,
                         sufficientShots=(ceil(24/margin**2) if margin>0 else None)))
    return rows


def mixed_sign_control():
    # Conjugation by X_0 sends both models to rings with both positive and negative bonds.
    times=np.linspace(0,float(T),33)
    es=edges(1,1)
    mixed=[(i,j,-w if 0 in (i,j) else w) for i,j,w in es]
    before=screen.FullSpectrum(6,es,FIELDS,times).scores(LEAVES,np.arange(len(times)))
    after=screen.FullSpectrum(6,mixed,FIELDS,times).scores(LEAVES,np.arange(len(times)))
    assert np.max(abs(before-after))<1e-12
    return dict(edges=mixed,target=list(mixed[0][:2]),spectralValues=after.size)


def component_series():
    # Full 64-dimensional, computational-basis traces through t^12, extracting
    # the lambda^2 mu^2 coefficient directly as well as the lower rectangular orders.
    ids=np.arange(64)
    z=[1-2*((ids>>j)&1) for j in range(6)]
    def differences(arr):
        return (arr[:,None]-arr[None,:]).astype(object)
    bridges=[differences(z[1]*z[4]),differences(z[3]*z[5])]
    all_traces=[]
    for sign in (1,-1):
        diag=differences(sum((sign if j==0 else 1)*z[j]*z[(j+1)%4] for j in range(4)))
        state=np.zeros((3,3,64,64),dtype=object)
        state[0,0,ids,ids^48]=1
        traces=[]
        for m in range(13):
            values=state[:,:,ids,ids^48].sum(axis=-1)
            assert not (values%64).any()
            traces.append(values//64)
            if m==12:
                break
            new=state*diag
            for site in (1,3):
                flip=ids^(1<<site)
                new+=state[:,:,flip,:]-state[:,:,:,flip]
            new[1:]+=state[:-1]*bridges[0]
            new[:,1:]+=state[:,:-1]*bridges[1]
            state=new
        all_traces.append(traces)
    seen=[]
    for m,(u,v) in enumerate(zip(*all_traces)):
        for i,j in zip(*np.nonzero(u-v)):
            seen.append([m,int(i),int(j),str(F((-1)**(m//2)*(u-v)[i,j],factorial(m)))])
    assert seen==[[12,2,2,'128/2025']]
    # Given homogeneous degree twelve in Hamiltonian couplings the direct scalar
    # checks also verify it at signed, unequal weights, beyond the 2x2 truncation.
    for a,b in [(1,1),(-2,3)]:
        base=edges(a,b)
        other=[(x,y,-w if i==0 else w) for i,(x,y,w) in enumerate(base)]
        diff=[x-y for x,y in zip(spin_moments(base,FIELDS,48,6),spin_moments(other,FIELDS,48,6))]
        assert diff[:5]==[0]*5 and F(diff[-1],factorial(12))==F(128,2025)*a*a*b*b
    return seen


def leading_misclassification():
    """At fixed T enclose the coefficient of lambda^2 mu^2 independently of a finite difference."""
    def cosine(h):
        arg=4*(1+h*h)*T*T
        term=F(1)
        total=term
        for j in range(1,150):
            term*=-arg/((2*j)*(2*j-1))
            if abs(term)<F(1,10**17):
                return total-abs(term),total+abs(term)
            total+=term
        raise ArithmeticError('cosine remainder')
    def quadratic(h):
        c,d=cosine(h)
        offset=-2*T*T*h*h/(1+h*h)
        return tuple(offset-(1-k)/(1+h*h)**2 for k in (c,d))
    x,y=quadratic(2)
    u,v=quadratic(0)
    low,high=x-v,y-u
    assert high<0
    coef=(ALPHA*high**2/2,ALPHA*low**2/2)
    bond=F(3,20)
    first=[floor(UNITS*coef[0]*bond**4),ceil(UNITS*coef[1]*bond**4)]
    exact=window(bond,bond)
    assert exact['upper']<UNITS//100<first[0]
    return dict(time=str(T),bond=str(bond),coefficient=[floor(UNITS*coef[0]),ceil(UNITS*coef[1])],
                leadingOnly=first,actualWindow=exact)


def calibration():
    eps=F(1,64)
    radius=ALPHA*4*T*T*2*eps**2
    rows=[]
    for g0,g2,leaf_g in [(eps,-eps,0),(0,0,1)]:
        fields=[g0,1,g2,1,leaf_g,leaf_g]
        for a,b in [(0,1),(1,0),(1,1)]:
            _,_,_,cert=full_integer(6,edges(a,b),fields,T,2,128)
            lo,hi=next(row[1:] for row in cert['bounds'] if row[0]==48)
            assert (hi<UNITS//100 if not a*b else lo>UNITS//100)
            rows.append(dict(fields=list(map(str,fields)),a=a,b=b,interval=[lo,hi]))
    strong=window(1,1)['lower']-ceil(UNITS*radius)
    assert radius<F(1,100) and strong>UNITS//100
    return dict(maxField=str(eps),uniformAxisUpper=ceil(UNITS*radius),uniformBothLower=strong,checks=rows)


def timings():
    rows=[]
    for args in [(4,(1,3),10,48,0),(4,(0,2),13,48,3),(6,(0,2),61,1,3)]:
        methods=[('compressed',lambda:frontier(*args)),('physical',lambda:physical_frontier(*args))]
        expected=methods[0][1]()
        for _,run in methods:
            assert run()==expected
        ns={name:[] for name,_ in methods}
        for rep in range(5):
            for name,run in methods[::1 if rep%2==0 else -1]:
                start=perf_counter_ns()
                answer=run()
                elapsed=perf_counter_ns()-start
                assert answer==expected
                ns[name].append(elapsed)
        rows.append(dict(args=args,frontier=expected,ns=ns))
    # Identical output task: decide whether any allowed leaf probe exceeds 0.01.
    g=FIELDS
    es=edges(1,1)
    def local():
        c,e,_=conditional_gap(6,es,g,[1,3],T,64,[48],True)
        return envelope(c,e,1,0,0,T,[48],[moments24(es,g,48)],64)['lower']>UNITS//100
    def all_spin():
        _,_,cert=full_reused(6,es,g,T,2,64,masks=[48])
        return cert['lower']>UNITS//100
    def formula():
        arc_controls.cache_clear()
        return window(1,1,pieces=64)['lower']>UNITS//100
    methods=[('arc',formula),('local',local),('full',all_spin)]
    ns={k:[] for k,_ in methods}
    for _,run in methods:
        assert run()
    for rep in range(6):
        for name,run in methods[rep%3:]+methods[:rep%3]:
            start=perf_counter_ns()
            ok=run()
            elapsed=perf_counter_ns()-start
            assert ok
            ns[name].append(elapsed)
    return dict(structural=rows,thresholdNs=ns)


def run():
    return dict(structure=structural(),separated=split_checks(),matrix=component_series(),
                measurements=measurements(),diagonalCrossing=diagonal_crossing(),
                timeCrossing=time_crossing(1,1),leadingTest=leading_misclassification(),
                calibration=calibration(),mixedSigns=mixed_sign_control(),timing=timings())


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    data=json.loads(json.dumps(run()))
    if args.verify:
        saved=json.loads(DATA.read_text(encoding='utf-8'))
        for d in (data,saved):
            del d['timing']
            for row in d['measurements']:
                del row['spectralDifference']
        assert data==saved
        print('Verified mixed powers, contours, full-model audits and benchmark answers.')
    else:
        DATA.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
        print(DATA.name)
