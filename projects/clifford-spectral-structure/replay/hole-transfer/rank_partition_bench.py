"""Time the preflight and Q=1,128 solve paths. Check outputs with independent assembly."""
import json
from fractions import Fraction as F
from random import Random
from time import perf_counter_ns
import numpy as np
import pyscf
from projector_bench import HERE
from projector_online_gap import projector
from projector_response import SPAN
from rank_partition import Screen
from rank_screen import operators,digest,solve


def check(h,v,independent,plan):
    ks=sorted(plan['cuts'])
    ts=np.unique(np.r_[np.linspace(-SPAN,SPAN,33),np.random.default_rng(97644).uniform(-SPAN,SPAN,32)])
    peak={k:dict(reference=0.,tilt=0.,minGap=1e30) for k in ks}
    for t in ts:
        a=h+t*v
        d,u=np.linalg.eigh(a)
        w=np.linalg.eigh(independent(t))[1]
        for k in ks:
            p=peak[k]
            p['minGap']=min(p['minGap'],float(d[k]-d[k-1]))
            p['reference']=max(p['reference'],float(np.linalg.norm(projector(u,k)-projector(w,k),2)))
            if plan['cuts'][k]['status']!='separated' or t==0:
                tilt=float(F(plan['eps']))*(np.outer(u[:,k-1],u[:,k-1])-np.outer(u[:,k],u[:,k]))
                plus,minus=[np.linalg.eigh(a+sign*tilt)[1] for sign in (1,-1)]
                p['tilt']=max(p['tilt'],float(np.linalg.norm(projector(plus,k)-projector(minus,k),2)))
    for k,entry in plan['cuts'].items():
        if entry['status']=='separated':
            leaves=entry['leaves']
            assert leaves[0][0]==-SPAN and leaves[-1][1]==SPAN
            assert all(a[1]==b[0] for a,b in zip(leaves,leaves[1:]))
            assert all(F(x[3])>2*F(plan['eps']) for x in leaves)
            assert min(x[3] for x in leaves)<=peak[k]['minGap']+1e-12
        elif entry['status']=='fragile':
            assert peak[k]['tilt']>.99
    return peak


def extra_graph(h,v):
    screen=Screen(h,v)
    for k in range(1,11):
        screen.cut(k)
    plan=screen.plan()
    # Every changed graph edge has nonnegative weight derivative, hence V is PSD.
    low,high=screen.chart(-SPAN),screen.chart(SPAN)
    endpoint={k:float(F(low['d'][k])-F(high['d'][k-1])-low['error']-high['error']) for k in range(1,11)}
    return plan,endpoint


def main(group):
    assert pyscf.lib.num_threads()==1
    rng=Random(615041)
    ts=np.random.default_rng(67381).uniform(-SPAN,SPAN,128)
    raw={}
    for name,h,v,ref in operators(group):
        runs=[]
        for rep in range(5):
            order=rng.sample(['evr','evx','ritz','weyl'],4)
            ns={}
            for method in order:
                start=perf_counter_ns()
                if method in ('ritz','weyl'):
                    plan=Screen(h,v,ritz=method=='ritz').plan()
                    prep=perf_counter_ns()-start
                    if method=='ritz':
                        cert=plan
                    else:
                        ablation=plan
                    if list(plan['ranks'].values())!=[1,5]:
                        ns[method]=[prep,None,None]
                        continue
                else:
                    prep=0
                for i,t in enumerate(ts):
                    solve(h,v,t,'evx' if method in ('ritz','weyl') else method)
                    if i==0:
                        first=perf_counter_ns()-start
                ns[method]=[prep,first,perf_counter_ns()-start]
            runs.append(dict(order=order,ns=ns))
        extended,endpoint=extra_graph(h,v) if group=='graphs' else (cert,None)
        raw[name]=dict(sha256=digest(h,v),n=len(h),runs=runs,cert=cert,weyl=ablation,
                       additional=extended if group=='graphs' else None,psdEndpoint=endpoint,
                       checks=check(h,v,ref,extended))
        print(name,cert['ranks'],cert['nodes'],ablation['nodes'],round(np.median([r['ns']['ritz'][0] for r in runs])*1e-6,2),flush=True)
    (HERE/f'rank-partition-{group}.json').write_text(json.dumps(raw,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    import sys
    main(sys.argv[1])
