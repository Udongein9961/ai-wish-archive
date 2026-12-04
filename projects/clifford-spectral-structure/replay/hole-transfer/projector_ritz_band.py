"""Grid-only test of enlarged Ritz spaces on the three long-bond counterexamples."""
from fractions import Fraction as F
import json
import numpy as np
from projector_bench import HERE,cases,grid,axial_dipole,reference
from projector_transfer import half_field
from projector_origin_bench import quarter_origin
from projector_response import (CLUSTERS,SPAN,assemble,graph_model,orth_output,output,polynomial,root_anchor)
from projector_gap_reuse import mesh


def main():
    ts=grid()*10
    items=[(n,p) for _,n,p,_ in [*cases(),*half_field()] if '2.5@' in n]
    items.extend((n,p) for n,p in quarter_origin() if '2.5@' in n)
    sources={}
    for file in ('projector-reuse.json','projector-origin.json'):
        sources.update(json.loads((HERE/file).read_bytes())['cases'])
    cards={}
    for n,p in items:
        o,_=axial_dipole(p,n)
        refs=reference(p,ts,o)
        h,v=assemble(p)
        results={}
        for rank in (0,5,6,7,8):
            norms=np.zeros((len(ts),3))
            assigned=np.zeros(len(ts),dtype=int)
            for j,(lo,hi) in enumerate(mesh(-SPAN,SPAN,6)):
                idx=np.flatnonzero(((ts>lo) if j else (ts>=lo))&(ts<=hi))
                a=root_anchor(h,v,(lo+hi)*.5,(hi-lo)*.5)
                step=a['u'].T@(a['step']@a['u'])
                groups=(slice(0,rank),) if rank else CLUSTERS
                models=[graph_model(a['d'],a['u'],step,sl,4) for sl in groups]
                assert all(m is not None for m in models)
                for i in idx:
                    assigned[i]+=1
                    x=(ts[i]-a['mid'])/a['width']
                    ys=[polynomial(m[0],x) for m in models]
                    if rank:
                        q=np.linalg.qr(ys[0],mode='reduced')[0]
                        small=q.T@((h+ts[i]*v)@q)
                        u=q@np.linalg.eigh((small+small.T)*.5)[1][:,:5]
                        mat=output(u[:,:1],u[:,1:5],o)
                    else:
                        mat=orth_output(*ys,o)
                    norms[i]=[np.linalg.norm(mat[k]-refs[i][k],2) for k in (0,1)]+[abs(mat[2]-refs[i][2])]
            assert np.all(assigned==1) and np.isfinite(norms).all()
            bad=list(map(int,np.flatnonzero(np.max(norms,axis=1)>1e-6)))
            if not rank:
                assert bad==sorted(i for i,_ in sources[n]['forcedFailures'])
                original=set(bad)
            results[rank]=dict(peak=norms.max(axis=0).tolist(),failures=bad,
                               badByOutput=(norms>1e-6).sum(axis=0).tolist(),
                               fixed=len(original-set(bad)),new=len(set(bad)-original))
        cards[n]=results
        print(n,[(k,len(d['failures']),d['new']) for k,d in results.items()],flush=True)
    assert len(cards)==3
    (HERE/'projector-ritz-band.json').write_text(json.dumps(dict(queries=len(ts),tolerance=str(F(1,10**6)),
        cases=cards),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()

