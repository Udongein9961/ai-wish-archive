"""Structural and independent Hilbert-space audits for the first nonzero bridge power."""
import argparse
from collections import Counter, deque
from fractions import Fraction as F
from math import factorial
import json
from pathlib import Path
import platform
from random import Random
from statistics import median
from time import perf_counter_ns

from branch_order import leaf_order, order, signal_bound
from branch_experiment import FIELDS, MASKS, T, coefficient_test, graph
from local_field_certificate import UNITS, conditional_gap, envelope, moments24
from local_field_experiment import full_integer, full_reused
from ring_experiment import spin_moments
import numpy as np


DATA = Path(__file__).with_name('branch-order-results.json')


def physical_order(n,root,active,probe,leaf_active):
    """Independent 0-1 BFS directly on physical X/Z Pauli labels plus target flux."""
    width = n+1
    flux = 1<<(2*width)
    bonds = [(1<<j)|(1<<((j+1)%n)) for j in range(n)]
    ordinary = [(p,(p<<width)^(flux if j==0 else 0)) for j,p in enumerate(bonds)]
    fields = [1<<j for j in range(width) if ((active|(int(leaf_active)<<n))>>j)&1]
    bridge = (1<<root)|(1<<n)
    goal = probe^flux
    work = deque([(0,probe)])
    distance = {probe:0}
    while work:
        cost,state = work.popleft()
        if cost!=distance[state]:
            continue
        if state==goal:
            return cost
        z = state>>width
        for mask,flip in ordinary:
            if (state&mask).bit_count()==1:
                dest = state^flip
                if dest not in distance or distance[dest]>cost:
                    distance[dest]=cost
                    work.appendleft((cost,dest))
        for field in fields:
            if z&field:
                dest = state^field
                if dest not in distance or distance[dest]>cost:
                    distance[dest]=cost
                    work.appendleft((cost,dest))
        if (state&bridge).bit_count()==1:
            dest = state^(bridge<<width)
            if dest not in distance or distance[dest]>cost+1:
                distance[dest]=cost+1
                work.append((cost+1,dest))
    return None


def support_audit():
    rows = []
    for n in (3,4,5,6,7,8):
        rng = Random(7900+n)
        count = Counter()
        if n<=4:
            rows_to_test = ((0,a,p,e) for a in range(1<<n) for p in range(1<<(n+1)) for e in (0,1))
        else:
            size = {5:100,6:72,7:36,8:24}[n]
            rows_to_test = [(rng.randrange(n),rng.randrange(1<<n),rng.randrange(1<<(n+1)),
                             rng.randrange(2)) for _ in range(size)]
        for r,a,p,e in rows_to_test:
            q = order(n,r,a,p,e)
            assert q == physical_order(n,r,a,p,e), (n,r,a,p,e,q)
            count[str(q)]+=1
        rows.append(dict(n=n,seed=None if n<=4 else 7900+n,counts=dict(count),queries=sum(count.values())))
    # Deliberately exercise higher powers and the effect of a vanishing leaf field.
    stress = Counter()
    for n in (6,8):
        for d in (1,2,n//2):
            a = ((1<<n)-1)^(1<<d)
            for p in (1,1<<d,1<<n):
                for e in (0,1):
                    q = order(n,0,a,p,e)
                    assert q==physical_order(n,0,a,p,e)
                    stress[str(q)]+=1
    rows.append(dict(test='one frozen field, selected probes',counts=dict(stress),queries=sum(stress.values())))
    return rows


def formula_audit():
    checks = 0
    for n in range(3,11):
        for a in range(1<<n):
            frozen = [j for j in range(n) if not (a>>j)&1]
            q = leaf_order(n,0,frozen)
            for leaf in (False,True):
                assert q==order(n,0,a,1<<n,leaf)
                checks += 1
    for n in (12,20,36,64,128):
        for site in range(1,n):
            assert leaf_order(n,0,[site])==order(n,0,((1<<n)-1)^(1<<site),1<<n)
            checks += 1
    big = []
    for n,d in [(64,1),(128,3),(4096,1),(4096,2048),(10**6,1),(10**6,125000)]:
        q = leaf_order(n,0,[d])
        verified = n<=128 or (n<=4096 and d==1)
        if verified:
            assert q==order(n,0,((1<<n)-1)^(1<<d),1<<n)
        big.append(dict(n=n,d=d,power=q,compressedAudit=verified))
    return dict(queries=checks,big=big)


def previous_case():
    cyclic = [0,1,3,5,4,2,6]
    def remap(mask):
        return sum(((mask>>v)&1)<<i for i,v in enumerate(cyclic))
    rows = []
    for root,physical in [(3,56),(5,56),(3,58),(3,60),(3,63)]:
        ranks = {str(p):order(6,cyclic.index(root),remap(physical),remap(p))
                 for p in range(1,128) if p.bit_count()<=2}
        rows.append(dict(root=root,physicalFieldMask=physical,orders=ranks,
                         counts=dict(Counter(map(str,ranks.values())))))
    old = json.loads(Path(__file__).with_name('branch-results.json').read_text(encoding='utf-8'))
    for check in old['coefficientTests']:
        q = rows[int(check['root']==5)]['orders'][str(check['mask'])]
        if check['identicallyZero']:
            assert q>check['bondPower']
        else:
            assert q==check['bondPower']
    return rows


def matrix_moments(n,root,bonds,fields,probe,power,depth):
    """Direct integer matrices in the computational basis. Trace [lambda^power] ad^j P."""
    dim = 1<<(n+1)
    states = np.arange(dim)
    z = [1-2*((states>>j)&1) for j in range(n+1)]
    bridge = z[root]*z[n]
    bridge_comm = (bridge[:,None]-bridge[None,:]).astype(object)
    operators = []
    for sign in (1,-1):
        energy = sum(w*(sign if j==0 else 1)*z[j]*z[(j+1)%n] for j,w in enumerate(bonds))
        diag = (energy[:,None]-energy[None,:]).astype(object)
        derivatives = [np.zeros((dim,dim),dtype=object) for _ in range(power+1)]
        derivatives[0][states,states^probe] = 1
        moments = []
        for m in range(depth+1):
            trace = sum(derivatives[power][states,states^probe])
            assert trace%dim==0
            moments.append(trace//dim)
            if m==depth:
                break
            for j in range(min(m+1,power),-1,-1):
                src = derivatives[j]
                out = diag*src
                for k,w in enumerate(fields):
                    if w:
                        flip = states^(1<<k)
                        out += w*(src[flip,:]-src[:,flip])
                if j:
                    out += bridge_comm*derivatives[j-1]
                derivatives[j] = out
        operators.append(moments)
    for m,(a,b) in enumerate(zip(*operators)):
        if a!=b:
            assert m%2==0
            return dict(timeDegree=m,coefficient=str(F((-1)**(m//2)*(a-b),factorial(m))))
    return None


def matrix_audit():
    rows = []
    for n,r,fields,p,q,depth in [
            (3,0,[1,1,1,1],8,2,18),
            (4,0,[1,0,-2,1,2],16,2,32),
            (4,0,[1,0,-2,1,2],16,4,36),
            (4,0,[2,2,1,-1,0],16,2,32),
            (4,0,[2,0,1,-1,0],1,4,24),
            (4,0,[2,1,1,-1,0],5,0,14)]:
        active = sum(int(bool(v))<<j for j,v in enumerate(fields[:-1]))
        predicted = order(n,r,active,p,bool(fields[-1]))
        bonds = [1,-2,1,2][:n]
        value = matrix_moments(n,r,bonds,fields,p,q,depth)
        if predicted==q:
            assert value is not None
        elif predicted is None or q<predicted:
            assert value is None
        rows.append(dict(n=n,root=r,bonds=bonds,fields=fields,probe=p,power=q,
                         predicted=predicted,testedThrough=depth,witness=value))
    return rows


def two_cycles():
    # The arm swap 2<->4, 3<->5 followed by X_0 relates the two flux models.
    edges = [(0,1,1),(0,2,1),(2,3,1),(3,1,1),(0,4,-1),(4,5,1),(5,1,1)]
    fields = [1,2,1,-1,1,-1]
    p = (1<<0)|(1<<3)|(1<<5)
    cases = []
    for weight in (-1,1):
        e = edges.copy()
        e[4] = (0,4,weight)
        flipped = [(a,b,-w if i==0 else w) for i,(a,b,w) in enumerate(e)]
        plus = spin_moments(e,fields,p,7)
        minus = spin_moments(flipped,fields,p,7)
        delta = [a-b for a,b in zip(plus,minus)]
        if weight<0:
            assert not any(delta)
        else:
            assert delta[1]!=0
        cases.append(dict(edge04=weight,deltaEvenMoments=delta))
    return dict(edges=edges,fields=fields,probe=p,cases=cases)


def decision_audit():
    cyclic = [0,1,3,5,4,2,6]
    def remap(mask):
        return sum(((mask>>v)&1)<<j for j,v in enumerate(cyclic))
    rows = []
    for root,bond,dense in [(3,F(1,8),False),(3,F(1),False),(5,F(1),False),(3,F(1),True)]:
        edges = graph(root,bond)
        g = [v or 1 for v in FIELDS] if dense else list(FIELDS)
        sites = [j for j,v in enumerate(g) if v]
        active = remap(sum(1<<j for j in sites if j<6))
        def decide(prune):
            candidates = MASKS
            if prune:
                candidates = []
                for p in MASKS:
                    q = order(6,cyclic.index(root),active,remap(p),bool(g[6]))
                    if F(24,25)**(2*p.bit_count())*signal_bound(q,T,bond)>F(1,100):
                        candidates.append(p)
            if not candidates:
                return False,0
            centers,err,_ = conditional_gap(7,edges,g,sites,T,64,candidates,True)
            deriv = [moments24(edges,g,p) for p in candidates]
            cert = envelope(centers,err,1,0,0,T,candidates,deriv,64)
            if cert['lower']<=UNITS//100<cert['upper']:
                raise ValueError('threshold unresolved on this grid')
            return cert['lower']>UNITS//100,len(candidates)
        def full():
            cert = full_reused(7,edges,g,T,2,64)[-1]
            if cert['lower']<=UNITS//100<cert['upper']:
                raise ValueError('full model unresolved')
            return cert['lower']>UNITS//100,len(MASKS)
        methods = [('allLocal',lambda:decide(False)),('prunedLocal',lambda:decide(True)),('full',full)]
        answers = {k:f() for k,f in methods}
        assert len({x[0] for x in answers.values()})==1
        samples = {k:[] for k,_ in methods}
        for rep in range(6):
            for k,f in methods[rep%3:]+methods[:rep%3]:
                start = perf_counter_ns()
                result = f()
                elapsed = perf_counter_ns()-start
                assert result==answers[k]
                samples[k].append(elapsed)
        rows.append(dict(root=root,bond=str(bond),dense=dense,above=answers['full'][0],
                         survivors=answers['prunedLocal'][1],total=len(MASKS),samplesNs=samples))
    return rows


def nearly_frozen():
    # Formerly frozen physical site 1 in the old ring. P={0,3} is bare-ring blind.
    eps,bond = F(1,32),F(1,8)
    g = list(FIELDS)
    g[1] = eps
    p = 9
    alpha = F(24,25)**4
    edges = graph(3,bond)
    plain = alpha*signal_bound(2,T,bond)
    stable = alpha*(signal_bound(4,T,bond)+8*T**4*bond**2*eps**2)
    _,_,_,cert = full_integer(7,edges,g,T,2,128)
    _,low,high = next(row for row in cert['bounds'] if row[0]==p)
    assert F(high,UNITS)<stable<F(1,100)<plain
    return dict(root=3,mask=p,changedSite=1,field=str(eps),bond=str(bond),
                T=str(T),quadraticUpper=str(plain),mixedUpper=str(stable),
                independentWindowPico=[low,high])


def timing():
    # Cold individual queries: no cached layouts, state graphs or prior answers.
    cases = [(4,0,13,16,True),(6,0,61,64,True),(6,0,63,9,True),(8,0,253,256,True)]
    rows = []
    for args in cases:
        q = order(*args)
        methods = [('compressed',order),('physicalPauli',physical_order)]
        if args[3]==1<<args[0]:
            methods.append(('leafFormula',lambda n,r,a,p,e:leaf_order(n,r,[j for j in range(n) if not (a>>j)&1])))
        samples = {name:[] for name,_ in methods}
        for _,method in methods:
            assert method(*args)==q
        for rep in range(5):
            for name,method in methods[rep%len(methods):]+methods[:rep%len(methods)]:
                start=perf_counter_ns()
                result=method(*args)
                elapsed=perf_counter_ns()-start
                assert result==q
                samples[name].append(elapsed)
        rows.append(dict(args=args,power=q,samplesNs=samples,medianNs={k:median(v) for k,v in samples.items()}))
    # Both decide whether the old quadratic channel is identically zero.
    samples = {'compressed':[],'previousExact':[]}
    methods = [('compressed',lambda:order(6,2,28,5)>2),
               ('previousExact',lambda:coefficient_test(3,9,2)['identicallyZero'])]
    # remapped original P={0,3} -> 5; fields={3,5,4} -> 28.
    for _,method in methods:
        assert method()
    for rep in range(5):
        for name,method in methods[::1 if rep%2==0 else -1]:
            start=perf_counter_ns()
            result=method()
            elapsed=perf_counter_ns()-start
            assert result
            samples[name].append(elapsed)
    return dict(python=platform.python_version(),platform=platform.platform(),rows=rows,
                previousQuadraticNs=samples)


def run():
    return dict(supportAudit=support_audit(),leafFormula=formula_audit(),oldGraph=previous_case(),
                matrices=matrix_audit(),twoCycles=two_cycles(),
                boundExample=str(F(24,25)**2*signal_bound(12,1,F(1,2))),timing=timing(),
                threshold=decision_audit(),nearlyFrozen=nearly_frozen())


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    result=json.loads(json.dumps(run()))
    if args.verify:
        saved=json.loads(DATA.read_text(encoding='utf-8'))
        del result['timing'],saved['timing']
        for data in (result,saved):
            for row in data['threshold']:
                del row['samplesNs']
        assert result==saved
        print('Verified structural audit, formula, matrix witnesses, counterexample, and benchmark answers.')
    else:
        DATA.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
        print(DATA.name)
