"""Independent integer-product replay of the dimension obstruction and angle certificates."""
from fractions import Fraction as F
from hashlib import sha256
import gzip
import json
import numpy as np
from projector_bench import HERE,grid,stats
from projector_response import assemble,CLUSTERS
from projector_two_sided import nodes,build_moving,INTERVALS,ENDS,SPAN
from projector_two_sided_bench import inputs
from projector_interior_ritz import Interior
from projector_gap_reuse import PAD,LIMIT,mesh
from projector_fast_audit import residual_coefficients
from projector_verify import fro,spectrum
from quadratic_checks import dyadic,product,trans,add,subtract,scale


def scalar(m):
    a,b=m
    assert a.size==1
    return F(int(a.item()),1<<b)


def endpoint(h,v,t,node):
    d,u=node
    he=add(h,scale(v,F(t)))
    ue=dyadic(u)
    orth=fro(subtract(product(trans(ue),ue),dyadic(np.eye(len(d)))))
    res=fro(subtract(product(he,ue),product(ue,dyadic(np.diag(d)))))
    eig=res/(1-orth)
    gap=F(d[5])-F(d[4])-eig
    assert min(1-orth,gap)>0
    return he,orth,eig,res/gap


def lower(x,leak):
    u,s,vt=np.linalg.svd(x,full_matrices=False)
    a,b=dyadic(u),dyadic(vt.T)
    ident=dyadic(np.eye(len(s)))
    oa=fro(subtract(product(trans(a),a),ident))
    ob=fro(subtract(product(trans(b),b),ident))
    x=dyadic(x)
    err=fro(subtract(x,product(product(a,dyadic(np.diag(s))),trans(b))))
    return ((1-oa)*(1-ob)*F(s[8])-err-sum(leak))/(F(3,2)*fro(x))


def supplemental(n,p,h,v,card,times,width):
    from projector_bench import axial_dipole
    assert len(times)==5 and stats([times])==card['stats']
    assert all(len(m['query'])==2049 and min(m['query'])>0 for row in times for m in row.values())
    he,ve=dyadic(h),dyadic(v)
    dims=width['9']['minimum']
    j=int(np.argmax(dims))
    l,r=INTERVALS[j]
    pts=[l,*[b for _,b in mesh(l,r,3)]]
    training=[np.linalg.eigh(h+t*v) for t in pts]
    leakage=[endpoint(he,ve,t,node)[-1] for t,node in zip(pts,training,strict=True)]
    x=np.column_stack([u[:,:5] for _,u in training])
    a,s,vt=np.linalg.svd(x,full_matrices=False)
    u,w=dyadic(a),dyadic(vt.T)
    ident=dyadic(np.eye(len(s)))
    oa=fro(subtract(product(trans(u),u),ident))
    ow=fro(subtract(product(trans(w),w),ident))
    err=fro(subtract(dyadic(x),product(product(u,dyadic(np.diag(s))),trans(w))))
    threshold=err+sum(leakage)+F(3,2)*LIMIT*fro(dyadic(x))
    lower_dim=sum((1-oa)*(1-ow)*F(v)>threshold for v in s)
    assert lower_dim>=dims[j]
    checks=dict(leaf=j,dimension=lower_dim)
    o,_=axial_dipole(p,n)
    for rank in (16,25):
        m=card['methods'][f'pod{rank}']
        assert not set(m['accepted']).intersection(width['5']['failures'][str(rank)])
        q=m['limiting'][1]
        t=(grid()*10)[q]
        solver=Interior(h,v,o,rank)
        solver.values(t)
        _,d,y,a,b=solver.last
        exact=add(he,scale(ve,F(t)))
        ev,e=spectrum(exact,h+t*v)
        frame=dyadic(y)
        floor=1-fro(subtract(product(trans(frame),frame),dyadic(np.eye(5))))
        gaps=[ev[1]-e-F(d[0]),min(F(d[1])-ev[0]-e,ev[5]-e-F(d[4]))]
        assert min(floor,*gaps)>0
        caps=[]
        for sl,gap,ub in zip(CLUSTERS,gaps,[a,b],strict=True):
            block=dyadic(y[:,sl])
            res=subtract(product(exact,block),product(block,dyadic(np.diag(d[sl]))))
            cap=fro(res)/(floor*gap)
            assert cap<=F(ub)
            caps.append(cap)
        checks[f'pod{rank}']=dict(query=q,upper=float(2*caps[0]+caps[1]))
    return checks


def replay(h,v,training,edata,i,order):
    l,r=INTERVALS[i]
    anchor,model=build_moving(h,v,l,r,training[i:i+2],order)
    radius=1+PAD
    mid,width,shift=map(F,(anchor['mid'],anchor['width'],anchor['shift']))
    hc=add(dyadic(h),scale(dyadic(v),mid))
    step=scale(subtract(dyadic(v),dyadic(float(shift)*np.eye(len(h)))),width)
    vnorm=fro(dyadic(v))
    caps=[]
    for sl,(yy,bb) in zip(CLUSTERS,model,strict=True):
        ys,bs=list(map(dyadic,yy)),list(map(dyadic,bb))
        zero=dyadic(np.zeros_like(yy[0]))
        rem=residual_coefficients(hc,step,ys,bs,zero,product,add,subtract)
        num=sum(radius**k*fro(x) for k,x in enumerate(rem))
        floor=1-fro(subtract(product(trans(ys[0]),ys[0]),dyadic(np.eye(sl.stop-sl.start))))
        floor-=sum(radius**k*fro(x) for k,x in enumerate(ys[1:],1))
        tail=sum(radius**k*fro(x) for k,x in enumerate(bs[2:],2))
        gaps=[]
        j=sl.stop
        left=dyadic(training[i][1][:,:j])
        left0=dyadic(training[i][1][:,:1])
        for side,z in enumerate((-radius,radius)):
            k=i+side
            he,orth,err,_=edata[k]
            right=dyadic(training[k][1][:,:j])
            leak=fro(subtract(right,product(left,product(trans(left),right)))) if side else F(0)
            angle=min(F(1),leak+orth)
            d=list(map(F,training[k][0]))
            low=d[j]-(d[j]-d[0])*angle**2-err
            high=scalar(product(trans(left0),product(he,left0)))/scalar(product(trans(left0),left0))
            line=add(bs[0],scale(bs[1],z))
            approx=bb[0]+float(z)*bb[1]
            sym=(approx+approx.T)*.5
            vals,e=spectrum(dyadic(sym),sym)
            dx=z*width
            gap=low-dx*shift-vals[-1]
            if sl.start:
                gap=min(gap,vals[0]-high+dx*shift)
            drift=abs(mid+dx-F(INTERVALS[i][side]))*vnorm
            gaps.append(gap-e-fro(subtract(line,dyadic(sym)))-drift-tail)
        assert min(floor,*gaps)>0
        caps.append(num/(floor*min(gaps)))
    return [*caps,2*caps[0]+caps[1]]


def main():
    record=json.loads((HERE/'projector-two-sided.json').read_bytes())
    assert all(sha256((HERE/f).read_bytes()).hexdigest()==v for f,v in record['hashes'].items())
    with gzip.open(HERE/'projector-two-sided-times.json.gz','rt') as f:
        raw=json.load(f)
    assert np.array_equal(raw['grid'],10*grid())
    assert np.array_equal(raw['offgrid'],np.random.default_rng(77108).uniform(-SPAN,SPAN,193))
    result={}
    widths=json.loads((HERE/'projector-static-width.json').read_bytes())
    interior=json.loads((HERE/'projector-interior.json').read_bytes())['cases']
    with gzip.open(HERE/'projector-interior-times.json.gz','rt') as f:
        interior_times=json.load(f)
    assert np.array_equal(interior_times['grid'],10*grid())
    for n,p in inputs():
        c=record['cases'][n]
        runs=raw['cases'][n]
        assert len(runs)==5 and stats([runs])==c['stats']
        assert all(len(m['query'])==2049 and min(m['query'])>0 for r in runs for m in r.values())
        assert c['directionHash']==sha256(p['direction'].tobytes()).hexdigest()
        h,v=assemble(p)
        training=nodes(h,v)
        he,ve=dyadic(h),dyadic(v)
        edata=[endpoint(he,ve,t,node) for t,node in zip([-SPAN,*ENDS],training,strict=True)]
        lbs=[]
        for i,b in enumerate(c['methods']['pod8']['lower']):
            x=np.column_stack([training[k][1][:,:5] for k in (i,i+1)])
            lb=lower(x,[edata[k][-1] for k in (i,i+1)])
            assert lb>=F(b)>LIMIT
            lbs.append(float(lb))
        result[n]=dict(minLower=min(lbs),verifiedLower=len(lbs))
        for method,order in [('angle5',2),('angle7',3)]:
            m=c['methods'][method]
            for entry in m['proofs']:
                assert entry is None or max(map(F,entry['bounds']))<LIMIT
            i=max(m['accepted'],key=lambda j:F(m['proofs'][j]['bounds'][-1]))
            cap=replay(h,v,training,edata,i,order)
            assert all(q<=F(b) for q,b in zip(cap,m['proofs'][i]['bounds'],strict=True))
            result[n][method]=dict(leaf=i,exactUpper=list(map(str,cap)))
        if n in interior:
            result[n]['interior']=supplemental(n,p,h,v,interior[n],interior_times['cases'][n],widths[n])
        print(n,flush=True)
    (HERE/'projector-two-sided-replay.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    main()

