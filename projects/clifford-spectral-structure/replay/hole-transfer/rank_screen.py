"""Frozen Bareiss rank screen on new molecular inputs and empirical graph Laplacians."""
from hashlib import sha256
import json
from random import Random
from time import perf_counter_ns
import networkx as nx
import numpy as np
import pyscf
from pyscf import fci
from scipy.linalg import eigh
from balanced_inputs import chains,molecular
from projector_bench import HERE
from projector_online_gap import enclosing_ranks
from projector_response import SPAN,assemble


def operators(group):
    if group=='molecules':
        for cases in (molecular(),chains(True)):
            for name,p,_ in cases:
                h,v=assemble(p)
                n=len(p['h'])
                def independent(t,p=p,n=n):
                    return fci.direct_spin1.pspace(p['h']+t*p.get('direction',p['h']),p['g'],
                                                  n,(p['a'],p['b']),np=n*n)[1]
                yield name,h,v,independent
    elif group=='graphs':
        assert nx.__version__=='3.5'
        for factory in (nx.karate_club_graph,nx.davis_southern_women_graph,nx.florentine_families_graph):
            graph=factory()
            nodes=list(graph)
            w=nx.to_numpy_array(graph,nodelist=nodes)
            hub=int(np.argmax(w.sum(axis=1)))
            changed=np.zeros_like(w)
            changed[hub]=w[hub]
            changed[:,hub]=w[:,hub]
            h=np.diag(w.sum(axis=1))-w
            v=250*(np.diag(changed.sum(axis=1))-changed)
            edges=list(graph.edges(data=True))
            incidence=np.zeros((len(w),len(edges)))
            weights=[]
            shifts=[]
            for j,(a,b,attr) in enumerate(edges):
                incidence[nodes.index(a),j]=1
                incidence[nodes.index(b),j]=-1
                weights.append(attr.get('weight',1))
                shifts.append(250 if nodes[hub] in (a,b) else 0)
            def independent(t,b=incidence,w=np.array(weights),s=np.array(shifts)):
                return (b*(w*(1+t*s)))@b.T
            yield factory.__name__,h,v,independent
    else:
        raise ValueError(group)


def solve(h,v,t,driver):
    _,q=eigh(h+t*v,subset_by_index=(0,4),driver=driver,check_finite=False)
    return q[:,:1]@q[:,:1].T,q[:,1:]@q[:,1:].T


def timed(f):
    start=perf_counter_ns()
    value=f()
    return perf_counter_ns()-start,value


def digest(h,v):
    return sha256(h.tobytes()+v.tobytes()).hexdigest()


def main(group):
    assert pyscf.lib.num_threads()==1
    rng=Random(8957)
    ts=np.random.default_rng(67381).uniform(-SPAN,SPAN,128)
    result={}
    for name,h,v,_ in operators(group):
        runs=[]
        for rep in range(3):
            clocks={}
            for method in rng.sample(['bareiss','evr','evx'],3):
                if method=='bareiss':
                    clocks[method],cert=timed(lambda:enclosing_ranks(h,v))
                else:
                    times=[timed(lambda:solve(h,v,t,method))[0] for t in ts]
                    clocks[method]=times
            runs.append(clocks)
        result[name]=dict(n=len(h),sha256=digest(h,v),cert=cert,ns=runs)
        print(name,[cert.get(k,{}).get('rank') for k in (1,5)],round(np.median([r['bareiss'] for r in runs])*1e-6,2),flush=True)
    (HERE/f'rank-frozen-{group}.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    import sys
    main(sys.argv[1])
