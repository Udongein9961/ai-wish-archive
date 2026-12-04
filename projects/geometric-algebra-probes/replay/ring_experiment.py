"""Independent spin-commutator, exterior-power and full-spectrum checks for ring_probes."""
from collections import defaultdict
from fractions import Fraction as F
from random import Random
from statistics import median
from time import perf_counter

from local_field_experiment import screen
import numpy as np

from ring_probes import generators, ring_budget_bound, ring_order, ring_signals


def spin_moments(edges,g,p,depth):
    terms=[((1<<i)|(1<<j),0,w) for i,j,w in edges]
    terms.extend((0,1<<j,w) for j,w in enumerate(g) if w)
    # Labels are (Z mask,X mask), basis operators X^x Z^z. Their HS norms equal one.
    state={(0,p):1}
    norms=[]
    for _ in range(depth):
        nxt=defaultdict(int)
        for (z,x),value in state.items():
            for a,b,w in terms:
                l=(a&x).bit_count()%2
                r=(z&b).bit_count()%2
                if l!=r:
                    nxt[z^a,x^b]+=2*(r-l)*w*value
        state={q:v for q,v in nxt.items() if v}
        norms.append(sum(v*v for v in state.values()))
    return norms


def exterior_moments(n,rotation,p,depth):
    """Differentiate the minors by the induced action on exterior powers over the integers."""
    if p.bit_count()!=n:
        return [0]*depth
    directed=[]
    for a,b,w in rotation:
        middle=((1<<max(a,b))-1)^((1<<(min(a,b)+1))-1)
        directed.extend([(1<<a,1<<b,middle,w),(1<<b,1<<a,middle,-w)])
    def advance(state):
        out=defaultdict(int)
        for mask,v in state.items():
            for a,b,between,w in directed:
                if mask&a and not mask&b:
                    out[mask^a^b]+=(-1 if (mask&between).bit_count()%2 else 1)*w*v
        return {q:v for q,v in out.items() if v}
    left,right={p:1},{((1<<(2*n))-1)^p:1}
    values=[]
    for _ in range(depth):
        left,right=advance(left),advance(right)
        values.append(sum(v*right.get(q,0) for q,v in left.items()))
    return values


def ring_checks():
    rows=[]
    for n in range(3,9):
        rng=Random(9040+n)
        sites=rng.sample(range(n),n)
        edges=[(v,sites[(j+1)%n],rng.choice([-2,-1,1,2])) for j,v in enumerate(sites)]
        rng.shuffle(edges)
        g=[rng.choice([-2,-1,0,1,2]) for _ in sites]
        swapped=[(a,b,(-w if j==0 else w)) for j,(a,b,w) in enumerate(edges)]
        order,bonds=ring_order(n,edges)
        masks=list(range(1<<n))
        times=np.linspace(0,1.25,17)
        dense=screen.FullSpectrum(n,edges,g,times).scores(masks,np.arange(len(times)))
        minors=ring_signals(n,edges,g,masks,times)
        err=float(abs(dense-minors).max())
        assert err<2e-13
        active=nonzero=nonalternating=0
        for j,p in enumerate(masks):
            a=spin_moments(edges,g,p,5)
            b=spin_moments(swapped,g,p,5)
            indices=sum(3<<(2*i) for i,v in enumerate(order) if p&(1<<v))
            x=exterior_moments(n,generators(order,bonds,g,-1),indices,5)
            y=exterior_moments(n,generators(order,bonds,g,1),indices,5)
            assert [i-j for i,j in zip(a,b)]==[i-j for i,j in zip(x,y)]
            active+=2*p.bit_count()==n
            signal=float(abs(minors[:,j]).max())
            nonzero+=signal>1e-10
            if any(((p>>v)^(p>>order[(i+1)%n]))&1==0 for i,v in enumerate(order)):
                nonalternating=max(nonalternating,signal)
        rows.append(dict(n=n,edges=edges,fields=g,eligible=active,gridNonzero=nonzero,
                         momentsChecked=5*len(masks),points=dense.size,maxError=err,
                         nonalternatingMax=nonalternating))
    assert ring_budget_bound(128,64)>F(1,100)>ring_budget_bound(130,65)
    assert ring_budget_bound(4096,3)==0
    # Attaining the readout bound requires a large enough probe, and not necessarily a long window.
    n=6
    even=[(j,(j+1)%n,2) for j in range(n)]
    values=ring_signals(n,even,[0]*n,[21,7],[np.pi/8])[0]
    assert abs(abs(values[0])-2)<1e-13 and abs(values[1])<1e-13
    return dict(rows=rows,even128=str(ring_budget_bound(128,64)),even130=str(ring_budget_bound(130,65)),
                ring4096k3=0,sharpExample=dict(n=6,uniformJ=2,mask=21,time='pi/8',absoluteIdealGap=2))


def ring_benchmark(rows):
    timings=[]
    for row in rows:
        n=row['n']
        if n%2:
            continue
        e,g=row['edges'],row['fields']
        masks=list(range(1<<n))
        t=np.linspace(0,1.25,17)
        def full():
            spec=screen.FullSpectrum(n,e,g,t,x_basis=True)
            return screen.batch_walsh(spec,t,masks)
        methods=dict(majorana=lambda:ring_signals(n,e,g,masks,t),fullWalsh=full)
        ref=full()
        assert abs(methods['majorana']()-ref).max()<2e-13
        ms={k:[] for k in methods}
        for j in range(8):
            for name in (methods if j%2==0 else reversed(methods)):
                start=perf_counter()
                out=methods[name]()
                ms[name].append(1000*(perf_counter()-start))
                assert abs(out-ref).max()<2e-13
        timings.append(dict(n=n,ms=ms,medianMs={k:median(v) for k,v in ms.items()}))
    return timings
