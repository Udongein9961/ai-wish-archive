"""Crossing witnesses from changes of invariant-block occupancy below a rank cut."""
from fractions import Fraction as F
from hashlib import sha256
import json
from random import Random
from time import perf_counter_ns
from zipfile import ZipFile
import networkx as nx
import numpy as np
from rank_crossing import HERE,SPAN,crossing_proofs,inertia


def graphs():
    assert nx.__version__=='3.5'
    for factory in (nx.karate_club_graph,nx.davis_southern_women_graph,nx.florentine_families_graph):
        yield factory.__name__,factory()
    path=HERE/'inputs/dolphins.zip'
    assert sha256(path.read_bytes()).hexdigest()=='42ad752c1711f2e9ab625aef0fb123463523a2590825b546b02ecac23735aa4c'
    with ZipFile(path) as z:
        yield 'dolphins',nx.parse_gml(z.read('dolphins.gml').decode('ascii').splitlines())


def indicator(labels):
    _,ids=np.unique(labels,axis=0,return_inverse=True)
    return np.eye(max(ids)+1,dtype=np.int64)[ids]


def partition(h,v,hub,twins_only):
    n=len(h)
    if twins_only:
        reps=[]
        groups=[]
        for i in range(n):
            for g,j in enumerate(reps):
                if all(np.count_nonzero(a[i]-a[j])==np.count_nonzero((a[i]-a[j])[[i,j]]) and
                       a[i,i]==a[j,j] for a in (h,v)):
                    groups.append(g)
                    break
            else:
                groups.append(len(reps))
                reps.append(i)
        return indicator(groups)
    t=indicator(np.arange(n)==hub)
    while True:
        refined=indicator(np.column_stack((t,h@t,v@t)))
        if refined.shape==t.shape:
            return t
        t=refined


def occupied(h,v,hub,twins_only=False,steps=1):
    t=partition(h,v,hub,twins_only)
    sizes=t.sum(axis=0)
    if len(sizes)==len(h):
        return [],list(map(int,sizes))
    for a in (h,v):
        block=a@t
        assert np.array_equal(block*sizes[:,None][np.argmax(t,axis=1)],t@(t.T@block))
    u=t/np.sqrt(sizes)
    qh,qv=[u.T@a@u for a in (h,v)]
    gram=np.diag(sizes)
    exact_blocks=[t.T@a@t for a in (h,v)]
    params=np.linspace(-SPAN,SPAN,steps+1)
    states=[]
    for s in params:
        d=np.linalg.eigvalsh(h+s*v)
        e=np.linalg.eigvalsh(qh+s*qv)
        state={}
        for k in range(1,11):
            if d[k]-d[k-1]>1e-9:
                cut=F(float((d[k]+d[k-1])/2))
                state[k]=(int(np.searchsorted(e,float(cut))),cut)
        states.append(state)
    cache={}
    def certify(index,k):
        if (index,k) not in cache:
            s=F(params[index])
            occ,cut=states[index][k]
            den=max(s.denominator,cut.denominator)
            def signed(a,b,g):
                return (a.astype(object)*den+b.astype(object)*(s.numerator*(den//s.denominator))
                        -g.astype(object)*(cut.numerator*(den//cut.denominator)))
            for a,b,g,count in ((h,v,np.eye(len(h),dtype=int),k),(*exact_blocks,gram,occ)):
                assert inertia(signed(a,b,g))==(count,0)
            cache[index,k]=dict(t=str(s),shift=str(cut),occupancy=occ)
        return cache[index,k]
    proofs=[]
    for k in range(1,11):
        valid=[i for i,row in enumerate(states) if k in row]
        for i,j in zip(valid,valid[1:]):
            if states[i][k][0]!=states[j][k][0]:
                proofs.append(dict(k=k,left=certify(i,k),right=certify(j,k)))
    return proofs,list(map(int,sizes))


def pencil(w,j):
    a=np.zeros_like(w)
    a[j]=w[j]
    a[:,j]=w[:,j]
    return np.diag(w.sum(axis=1))-w,250*(np.diag(a.sum(axis=1))-a)


def main():
    rng=Random(33715)
    archive=json.loads((HERE/'rank-crossings.json').read_bytes())
    data={}
    for name,g in graphs():
        w=nx.to_numpy_array(g,dtype=np.int64)
        rows=[]
        for j,node in enumerate(g):
            h,v=pencil(w,j)
            times={}
            answers={}
            for _ in range(3):
                for method in rng.sample(['old','twins','cells'],3):
                    start=perf_counter_ns()
                    if method=='old':
                        ans=crossing_proofs(h,v)
                    else:
                        ans,sizes=occupied(h,v,j,method=='twins')
                    times.setdefault(method,[]).append(perf_counter_ns()-start)
                    keys=sorted({x['k'] for x in ans})
                    assert method not in answers or answers[method]==keys
                    answers[method]=keys
                    if method=='cells':
                        cert=ans
                        shape=sizes
            if name in archive:
                assert answers['old']==sorted({x['k'] for x in archive[name]['rows'][j]['proofs']})
            rows.append(dict(node=str(node),ns=times,ranks=answers,cells=shape,proofs=cert))
        data[name]=rows
        print(name,{m:sum(len(r['ranks'][m]) for r in rows) for m in times},flush=True)
    (HERE/'rank-equitable.json').write_text(json.dumps(data,indent=2)+'\n')


if __name__=='__main__':
    main()
