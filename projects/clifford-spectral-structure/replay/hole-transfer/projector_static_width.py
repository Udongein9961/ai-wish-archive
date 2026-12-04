"""Interior snapshot controls and certified lower bounds on static trial dimension."""
from fractions import Fraction as F
import json
import numpy as np
from projector_fast_audit import Ball
from projector_gap_reuse import mesh,LIMIT
from projector_response import assemble,orth_output
from projector_bench import HERE,grid,axial_dipole,reference
from projector_two_sided import INTERVALS,endpoint_leakage,symmetric
from projector_two_sided_bench import inputs,errors


def minimum_dimension(x,svd,leak):
    a,s,vt=svd
    u,v=Ball(a),Ball(vt.T)
    ident=Ball(np.eye(len(s)))
    oa=u.T().mul(u).plus(ident,-1).upper()
    ob=v.T().mul(v).plus(ident,-1).upper()
    assert max(oa,ob)<1 and all(w is not None for w in leak)
    xb=Ball(x)
    err=xb.plus(u.mul(Ball(np.diag(s))).mul(v.T()),-1).upper()
    threshold=sum(leak)+F(3,2)*LIMIT*xb.upper()+err
    return sum((1-oa)*(1-ob)*F(val)>threshold for val in s)


def main():
    ts=10*grid()
    cards={}
    for n,p in inputs():
        if '@seven-eighths' not in n:
            continue
        h,v=assemble(p)
        o,_=axial_dipole(p,n)
        refs=reference(p,ts,o)
        cached={}
        for lo,hi in INTERVALS:
            for a,b in mesh(lo,hi,3):
                for t in (a,b):
                    if t not in cached:
                        node=np.linalg.eigh(h+t*v)
                        cached[t]=(node[1][:,:5],endpoint_leakage(h,v,t,node))
        card={}
        for depth,ranks in [(0,[]),(1,[15]),(2,[16,20,25]),(3,[])]:
            dims=[]
            violations={k:[] for k in ranks}
            peaks={k:np.zeros(3) for k in ranks}
            for j,(lo,hi) in enumerate(INTERVALS):
                pts=[lo,*[b for _,b in mesh(lo,hi,depth)]]
                x=np.column_stack([cached[t][0] for t in pts])
                svd=np.linalg.svd(x,full_matrices=False)
                dims.append(minimum_dimension(x,svd,[cached[t][1] for t in pts]))
                idx=np.flatnonzero(((ts>lo) if j else (ts>=lo))&(ts<=hi))
                for k in ranks:
                    q=svd[0][:,:k]
                    kh,kv=[symmetric(q.T@(m@q)) for m in (h,v)]
                    for i in idx:
                        y=q@np.linalg.eigh(kh+ts[i]*kv)[1][:,:5]
                        err=errors(orth_output(y[:,:1],y[:,1:],o),refs[i],True)
                        assert np.isfinite(err).all()
                        peaks[k]=np.maximum(peaks[k],err)
                        if max(err)>1e-6:
                            violations[k].append(int(i))
            card[len(pts)]=dict(minimum=dims,failures=violations,peak={k:v.tolist() for k,v in peaks.items()})
        cards[n]=card
        print(n,[(k,min(c['minimum']),max(c['minimum']),[(r,len(f)) for r,f in c['failures'].items()])
                 for k,c in card.items()],flush=True)
    (HERE/'projector-static-width.json').write_text(json.dumps(cards,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()

