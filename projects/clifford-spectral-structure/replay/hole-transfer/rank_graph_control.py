"""A monotone-Laplacian certificate and a symmetry-labelled observable at the crossing."""
from fractions import Fraction as F
import json
from random import Random
from time import perf_counter_ns
import numpy as np
from projector_bench import HERE
from projector_response import SPAN
from rank_partition import Screen
from rank_screen import operators,solve


def monotone(h,v):
    # An integer weighted graph Laplacian with nonnegative weights is PSD.
    off=v.copy()
    np.fill_diagonal(off,0)
    assert np.array_equal(v,np.rint(v)) and abs(v).max()<2**30 and max(off.ravel())<=0
    assert np.array_equal(v,v.T) and np.all(v.sum(axis=1)==0)
    screen=Screen(h,v)
    leaves=[]
    def visit(l,r,depth):
        left,right=screen.chart(l),screen.chart(r)
        gaps=[F(left['d'][k])-F(right['d'][k-1])-left['error']-right['error'] for k in (1,5)]
        if min(gaps)>2*screen.eps:
            leaves.append([l,r,*[float(np.nextafter(float(g),-np.inf)) for g in gaps]])
            return True
        if depth==10:
            return False
        mid=(l+r)*.5
        return visit(l,mid,depth+1) and visit(mid,r,depth+1)
    ok=visit(-SPAN,SPAN,0)
    return dict(ok=ok,leaves=leaves,nodes=len(screen.charts))


def main():
    rng=Random(54109)
    ts=np.random.default_rng(67381).uniform(-SPAN,SPAN,128)
    records={}
    for name,h,v,_ in operators('graphs'):
        runs=[]
        for _ in range(7):
            clocks={}
            for method in rng.sample(['generic','psd','direct'],3):
                start=perf_counter_ns()
                if method=='generic':
                    assert Screen(h,v).plan()['ranks']=={1:1,5:5}
                if method=='psd':
                    result=monotone(h,v)
                    assert result['ok']
                prep=perf_counter_ns()-start
                for i,t in enumerate(ts):
                    solve(h,v,t,'evx')
                    if not i:
                        first=perf_counter_ns()-start
                clocks[method]=[prep,first,perf_counter_ns()-start]
            runs.append(clocks)
        records[name]=dict(monotone=result,runs=runs)
        if 'davis' in name:
            case=json.loads((HERE/'rank-crossings.json').read_bytes())[name]['localized'][0]
            i,j,e,s=case['mode']
            z=np.eye(len(h))[i]-np.eye(len(h))[j]
            p=np.outer(z,z)/2
            assert np.array_equal(p@p,p) and np.array_equal(h@p,e*p) and np.array_equal(v@p,s*p)
            overlap=[]
            for t in (-SPAN,SPAN):
                q=np.linalg.eigh(h+t*v)[1][:,:4]
                overlap.append(float(np.linalg.norm(z@q)**2/2))
            assert overlap[0]<1e-12 and abs(overlap[1]-1)<1e-12
            records[name]['antisymmetricWeightInRankFour']=overlap
    (HERE/'rank-graph-control.json').write_text(json.dumps(records,indent=2)+'\n')


if __name__=='__main__':
    main()
