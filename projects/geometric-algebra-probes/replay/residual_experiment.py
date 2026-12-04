"""Reproduce the single-arc error certificates and independent complete-ring audits."""
import argparse
from collections import Counter,deque
from fractions import Fraction as F
from functools import lru_cache
import json
from math import ceil,factorial,floor
from pathlib import Path
from statistics import median
from time import perf_counter_ns

from local_field_experiment import screen  # fixes BLAS thread count before loading NumPy
from local_field_certificate import conditional_gap,envelope,moments24
from residual_arc import ALPHA,UNIT,certify,leaf_protocol,leakage_bound,tolerated,trajectory
from residual_order import single_power
import numpy as np


DATA=Path(__file__).with_name('residual-results.json')
T=F(9,4)


def arc(L,r,bridge=1,leaf=0):
    return ((1,)*L,(1,)*(L-1),r,bridge,leaf)


def model(arcs,e0,e1,switch):
    L,M=(len(item[0]) for item in arcs)
    n=L+M
    paths=[list(range(L+1)),[0,*range(n-1,L-1,-1)]]
    edges=[]
    fields=[0]*(n+2)
    fields[0],fields[L]=e0,e1
    for i,((b,g,r,w,h),path) in enumerate(zip(arcs,paths)):
        edges.extend((u,v,j) for u,v,j in zip(path,path[1:],b))
        for u,field in zip(path[1:-1],g):
            fields[u]=field
        fields[n+i]=h
        edges.append((path[r],n+i,w*int(switch=='both' or switch=='AB'[i])))
    return n+2,edges,fields,3<<n


def physical_orders(L,M,r,s,leaf_field,unread_root=None):
    """Direct Pauli graph with two marked field steps, bitset of splits at minimum total cost."""
    n=L+M
    width=n+1+int(unread_root is not None)
    flux=1<<(2*width)
    initial=1<<n
    goal=initial^flux
    diagonal=[((1<<i)|(1<<((i+1)%n)),flux if i==0 else 0) for i in range(n)]
    diagonal.append(((1<<(r if s=='A' else n-r))|(1<<n),0))
    if unread_root is not None:
        diagonal.append(((1<<unread_root)|(1<<(n+1)),0))
    ordinary=[(s,s<<width|f) for s,f in diagonal]
    free_x=sum(1<<i for i in range(width) if i not in (0,L) and (i<n or leaf_field))
    layer={initial:1}
    before=set()
    cost=0
    while layer:
        work=deque(layer)
        while work:
            q=work.popleft()
            splits=layer[q]
            flips=[step for mask,step in ordinary if (q&mask).bit_count()==1]
            x=(q>>width)&free_x
            while x:
                bit=x&-x
                flips.append(bit)
                x^=bit
            for step in flips:
                dest=q^step
                if dest not in before and splits&~layer.get(dest,0):
                    layer[dest]=layer.get(dest,0)|splits
                    work.append(dest)
        if goal in layer:
            return [(i,cost-i) for i in range(cost+1) if (layer[goal]>>i)&1]
        before.update(layer)
        following={}
        for q,splits in layer.items():
            for site in (0,L):
                dest=q^(1<<site)
                if (q>>(width+site))&1 and dest not in before:
                    following[dest]=following.get(dest,0)|(splits<<int(site==0))
        layer=following
        cost+=1
    return []


def order_audit():
    rows=[]
    for L,M in [(2,2),(2,4),(4,2),(4,4),(2,6)]:
        for s in ('A','B'):
            active,off=(L,M) if s=='A' else (M,L)
            for r in sorted({1,active//2}):
                for h in ([0,1] if L+M<=6 else [0]):
                    result=physical_orders(L,M,r,s,h)
                    assert result==[(i,2*off-i) for i in range(0,2*off+1,2)]
                    rows.append(dict(lengths=[L,M],on=s,rootOffset=r,leafField=h,orders=result))
    # With the unused leaf attached the same high-order formula need not hold.
    for L,M in ((2,2),(2,4),(4,4)):
        for h in (0,1):
            pair=(arc(L,1,1,h),arc(M,1,1,h))
            splits=physical_orders(L,M,1,'A',h,L+M-1)
            assert single_power(pair,0)==sum(splits[0])
            rows.append(dict(lengths=[L,M],measured='A',unreadLeafAttached=True,leafField=h,orders=splits))
    return rows


def moments(switch,degree,depth):
    """Exact Pauli moments along e0=e1=e, retaining polynomial degrees through 'degree'."""
    width,es,g,p=model((arc(2,1),arc(2,1)),1,1,switch)
    terms=[((1<<i)|(1<<j),0,int(k==0),0) for k,(i,j,w) in enumerate(es) if w]
    terms += [(0,1<<i,0,int(i in (0,2))) for i,h in enumerate(g) if h]
    rows=[]
    for sign in (1,-1):
        @lru_cache(None)
        def moves(label):
            z,x=divmod(label,1<<width)
            return [(((z^u)<<width)|(x^v),q,2*(r-l)*(sign if target else 1))
                    for u,v,target,q in terms
                    for l,r in [((u&x).bit_count()%2,(v&z).bit_count()%2)] if l!=r]
        state={(p,0):1}
        table=[]
        for _ in range(depth):
            new=Counter()
            for (label,k),amp in state.items():
                for dest,d,w in moves(label):
                    if k+d<=degree:
                        new[dest,k+d]+=amp*w
            state={key:v for key,v in new.items() if v}
            table.append(sum(v*state.get((label,degree-k),0) for (label,k),v in state.items()))
        rows.append(table)
    first=next(((2*j,str(F((-1)**j*(u-v),factorial(2*j)))) for j,(u,v) in enumerate(zip(*rows),1) if u!=v),None)
    return dict(switch=switch,residualPower=degree,through=2*depth,first=first)


def settings_table():
    cases=[
        ('square',arc(2,1),arc(2,1),T),
        ('2+4',arc(2,1),arc(4,2),T),('2+4-longer-window',arc(2,1),arc(4,2),F(3)),
        ('centred-short',arc(4,2),arc(4,2),T),('centred',arc(4,2),arc(4,2),F(4)),
        ('mixed-roots',arc(4,1),arc(4,2),F(4)),('near-same-end',arc(4,1),arc(4,1),F(5)),
        ('near-opposite-ends',arc(4,1),arc(4,3),F(5)),('2+6',arc(2,1),arc(6,3),F(6)),
        ('odd-arcs',arc(3,1),arc(3,1),F(4)),
        ('dynamic-leaves',arc(2,1,1,1),arc(4,2,1,-1),T)]
    rows=[]
    for name,a,b,t in cases:
        S=leaf_protocol((a,b),t,128)
        radii={key:tolerated(S,t,key) for key in ('globalBound','local','combined')}
        assert (radii['combined'] is None or radii['combined']>=radii['local']>=radii['globalBound'])
        rows.append(dict(name=name,arcs=[a,b],T=str(t),ticks=128,radiusMicros=radii,
                         exclusiveRadiusMicros=tolerated(S,t,exclusive=True),
                         singlePowers=[S[i]['singlePower'] for i in ('A','B')],
                         frozenPeak=[max(S['both']['lower']),S['both']['windowUpper']],
                         atOneTwentieth=certify(S,t,F(1,20)),
                         atOneThirtySecond=certify(S,t,F(1,32)),
                         atCertifiedRadius=None if radii['combined'] is None else
                         certify(S,t,F(radii['combined'],10**6))))
    return rows


def full_node(arcs,e0,e1,switch,t,count,reuse,all_reads=False):
    n,es,g,p=model(arcs,e0,e1,switch)
    sites=[i for i,v in enumerate(g) if v]
    masks=[p,1<<(n-2),1<<(n-1)] if all_reads else [p]
    centers,err,_=conditional_gap(n,es,g,sites,t,count,masks,reuse)
    cert=envelope(centers,err,1,0,0,t,masks,[moments24(es,g,m) for m in masks],count)
    return centers[:,0],err,cert


def arc_audit():
    rows=[]
    for spec in (arc(2,1),arc(4,1),((1,-2,1,F(1,2)),(F(3,4),-1,2),2,F(-1,2),F(1,2))):
        b,g,r,w,leaf=spec
        t=F(3,2)
        count=64
        data=trajectory(*spec,t,count)
        d=1<<len(b)
        ix=np.arange(d)
        z=[1-2*((ix>>i)&1) for i in range(len(b))]
        ops=[]
        for s in range(4):
            energy=b[0]*z[0]*(1-2*(s&1))+b[-1]*z[-2]*(1-2*(s//2))+w*z[r-1]*z[-1]
            H=np.diag(np.asarray(energy+sum(v*z[j]*z[j+1] for j,v in enumerate(b[1:-1])),dtype=float))
            for i,v in enumerate([*g,leaf]):
                H[ix,ix^(1<<i)]+=float(v)
            eig,V=np.linalg.eigh(H)
            ts=np.linspace(0,float(t),2*count+1)
            U=(V[None,:,:]*np.exp(-1j*ts[:,None,None]*eig))@V.T
            ops.append(U.conj().swapaxes(1,2)@U[:,ix^(d//2),:])
        ops=np.stack(ops,axis=1)
        correlations=ops[::2,:,ix,ix^(d//2)].real.mean(axis=-1)
        diff=float(np.max(abs(correlations-data['c']/UNIT)))
        assert diff<=data['cError']/UNIT+1e-13
        for i in range(2):
            gap=np.sqrt((abs(ops-ops[:,np.arange(4)^(1<<i)])**2).sum(axis=(2,3))/d)
            for offset in (0,1,2):
                assert np.all(gap[offset:offset+2*count:2]<=data['delta'][:,i]/UNIT+1e-13)
        rows.append(dict(length=len(b),root=r,bridge=str(w),leaf=str(leaf),samples=4*(count+1),
                         normTests=8*3*count,maxCorrelationDifference=diff,
                         certificateErrorPico=data['cError']))
    return rows


def box_cover(arcs,eps,sub,tick):
    """Whole-model bilinear cover in (e0,e1); one common 'on' witness for the box."""
    count=64
    step=eps/sub
    # In these two layouts the roots sit at arc midpoints; exchanging both
    # boundary labels preserves the graph up to cycle sign gauge. Still sample
    # the entire grid, so no boundary-exchange assumption enters the certificate.
    positive=None
    axis=0
    single=0
    on=2*UNIT
    for i in range(sub+1):
        for j in range(sub+1):
            for sw in ('both','A','B'):
                centers,err,cert=full_node(arcs,i*step,j*step,sw,T,count,True,sw=='both')
                if sw=='both':
                    single=max(single,*(row[2] for row in cert['bounds'][1:]))
                    signed=int(centers[tick])
                    if positive is None:
                        positive=1 if signed>=0 else -1
                    on=min(on,floor(ALPHA*(positive*signed-ceil(UNIT*err))))
                else:
                    axis=max(axis,cert['upper'])
    pad=ceil(UNIT*ALPHA*2*T**2*step**2)
    result=dict(eps=str(eps),subdivisions=sub,fullModelSolves=3*(sub+1)**2,pad=pad,
                time=str(T*tick/count),bothLower=on-pad,axisUpper=axis+pad,
                singleUpper=single+ceil(UNIT*F(24,25)**2*2*T**2*step**2))
    assert result['bothLower']>UNIT//100>max(result['axisUpper'],result['singleUpper']),result
    return result


def audits():
    rows=[]
    # Independent complete Z-basis spectrum. Nonzero leaf fields are included.
    for a,b,t,eps in [(arc(2,1),arc(2,1),T,F(1,20)),(arc(2,1),arc(4,2),T,F(1,20)),
                       (arc(2,1,1,1),arc(4,2,1,-1),T,F(1,16)),
                       (arc(4,1),arc(4,1),F(5),F(1,16))]:
        S=leaf_protocol((a,b),t,128)
        for sw in ('both','A','B'):
            n,es,g,p=model((a,b),eps,-eps,sw)
            ts=np.linspace(0,float(t),17)
            eig=screen.FullSpectrum(n,[(i,j,float(w)) for i,j,w in es],list(map(float,g)),ts)
            masks=[p,1<<(n-2),1<<(n-1)] if sw=='both' else [p]
            spectra=np.abs(eig.scores(masks,np.arange(len(ts))))
            values=spectra[:,0]*float(ALPHA)
            delta=np.array(S[sw]['local'][::8])*float(eps)**2/UNIT
            lower=np.array(S[sw]['lower'][::8])/UNIT-delta
            upper=np.array(S[sw]['upper'][::8])/UNIT+delta
            assert np.all(values>=lower-1e-12) and np.all(values<=upper+1e-12)
            if sw!='both':
                cap=certify(S,t,eps)['axisUpper'][sw]/UNIT
                assert values.max()<=cap+1e-12
            else:
                caps=certify(S,t,eps)['singleUpper']
                for j,key in enumerate(('A','B'),1):
                    assert spectra[:,j].max()*float(F(24,25)**2)<=caps[key]/UNIT+1e-12
            rows.append(dict(lengths=[len(a[0]),len(b[0])],leafFields=[a[-1],b[-1]],switch=sw,
                             fields=[str(eps),str(-eps)],T=str(t),spectralPoints=spectra.size,
                             sampledPeak=float(values.max())))
    # These pairs have identical frozen signals by reflecting the second arc.
    # At g0=g4=3/4, the continuous-time conclusions differ.
    failure=[]
    for b in (arc(4,1),arc(4,3)):
        _,_,cert=full_node((arc(4,1),b),F(3,4),F(3,4),'both',F(5),96,True)
        failure.append(dict(offsets=[1,b[2]],bothInterval=[cert['lower'],cert['upper']]))
    assert failure[0]['bothInterval'][0]>UNIT//100>failure[1]['bothInterval'][1],failure
    _,_,sq=full_node((arc(2,1),arc(2,1)),1,1,'A',T,128,False)
    assert sq['lower']>UNIT//100
    return dict(spectrum=rows,reflection=failure,squareSingleAtUnitFields=[sq['lower'],sq['upper']])


def benchmark():
    """All three methods must certify both off settings and the fixed on-time T over the same box."""
    arcs=(arc(2,1),arc(4,2))
    eps=F(1,20)
    def local():
        trajectory.cache_clear()
        single_power.cache_clear()
        S=leaf_protocol(arcs,T,128)
        on=S['both']['lower'][-1]-ceil(eps**2*S['both']['local'][-1])
        cert=certify(S,T,eps)
        return on>UNIT//100>max(*cert['axisUpper'].values(),*cert['singleUpper'].values())
    def full():
        result=box_cover(arcs,eps,2,64)
        return result['bothLower']>UNIT//100>max(result['axisUpper'],result['singleUpper'])
    def mixed():
        # Share the structural leakage theorem and propagate only the 'both' model.
        # No continuous-time envelope is needed for the single prescribed witness.
        single_power.cache_clear()
        nodes=[]
        for i in range(3):
            for j in range(3):
                n,es,g,p=model(arcs,i*eps/2,j*eps/2,'both')
                c,e,_=conditional_gap(n,es,g,[s for s,v in enumerate(g) if v],T,64,[p],True)
                nodes.append((int(c[-1,0]),ceil(UNIT*e)))
        side=1 if nodes[0][0]>=0 else -1
        lower=min(ALPHA*(side*w-e) for w,e in nodes)-UNIT*2*ALPHA*T**2*(eps/2)**2
        axes=max(leakage_bound(l,T,eps,eps) for l in (2,4))
        singles=max(leakage_bound(single_power(arcs,i)//2,T,eps,eps)/F(24,25)**2 for i in (0,1))
        return lower>UNIT//100 and max(axes,singles)<F(1,100)
    methods=[('arcOnly',local),('fullBox',full),('fullWithAxisTheorem',mixed)]
    data={name:[] for name,_ in methods}
    for _,f in methods:
        assert f()
    for r in range(6):
        for name,f in methods[r%3:]+methods[:r%3]:
            start=perf_counter_ns()
            ok=f()
            elapsed=perf_counter_ns()-start
            assert ok
            data[name].append(elapsed)
    return dict(ns=data,medianMs={name:median(v)/10**6 for name,v in data.items()})


def run():
    checks=[moments('A',2,16),moments('A',4,18),moments('both',2,16)]
    assert checks[0]['first'] is None and all(x['first'] is not None for x in checks[1:])
    return dict(frontiers=order_audit(),moments=checks,windows=settings_table(),audits=audits(),arcAudit=arc_audit(),
                squareBox=box_cover((arc(2,1),arc(2,1)),F(1,4),8,58),
                sixBox=box_cover((arc(2,1),arc(4,2)),F(1,20),2,64),timing=benchmark())


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    data=json.loads(json.dumps(run()))
    if args.verify:
        saved=json.loads(DATA.read_text(encoding='utf8'))
        del data['timing'],saved['timing']
        for new,old in zip(data['audits']['spectrum'],saved['audits']['spectrum']):
            assert abs(new.pop('sampledPeak')-old.pop('sampledPeak'))<1e-11
        for new,old in zip(data['arcAudit'],saved['arcAudit']):
            assert abs(new.pop('maxCorrelationDifference')-old.pop('maxCorrelationDifference'))<1e-11
        assert data==saved
        print('Verified single-arc certificates, residual powers, full boxes, spectra, and counterexamples.')
    else:
        DATA.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
        print(DATA.name)
