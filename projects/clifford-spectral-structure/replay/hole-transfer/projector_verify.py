"""Recompute all cost summaries and replay three limiting fine-cell proofs in rational arithmetic."""
import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
import numpy as np
from projector_response import CLUSTERS,SPAN,BUDGET,assemble,graph_model,root_anchor
from projector_transfer import cases,half_field
from projector_bench import HERE,grid,stats
from projector_fast_audit import residual_coefficients
from quadratic_checks import dyadic,add,subtract,product,trans,scale,upper
from curve_checks import sqrt_upper


def fro(m):
    a,b=m
    return sqrt_upper(F(int((a*a).sum()),1<<(2*b)))


def spectrum(exact,approx):
    d,u=np.linalg.eigh(approx)
    ue=dyadic(u)
    floor=1-upper(subtract(product(trans(ue),ue),dyadic(np.eye(len(d)))))
    assert floor>0
    return list(map(F,d)),fro(subtract(product(exact,ue),product(ue,dyadic(np.diag(d)))))/floor


def replay(p,lo,hi,cell):
    h0,v0=assemble(p)
    mid,width=(lo+hi)*.5,(hi-lo)*.5
    a=root_anchor(h0,v0,mid,width)
    d,u=a['d'],a['u']
    s=u.T@(a['step']@u)
    h=add(dyadic(h0),scale(dyadic(v0),F(mid)))
    v=scale(subtract(dyadic(v0),dyadic(a['shift']*np.eye(len(d)))),F(width))
    z=(cell['lo']+cell['hi'])*.5
    eta=F((cell['hi']-cell['lo'])*.5)+F(1,2**45)
    rho=abs(F(z))+eta
    out,eo=spectrum(add(h,scale(v,F(z))),a['hc']+z*a['step'])
    caps=[]
    for sl in CLUSTERS:
        yy,bb=graph_model(d,u,s,sl,4)
        ys,bs=list(map(dyadic,yy)),list(map(dyadic,bb))
        rem=residual_coefficients(h,v,ys,bs,dyadic(np.zeros_like(yy[0])),product,add,subtract)
        num=sum(rho**i*fro(m) for i,m in enumerate(rem))
        floor=1-fro(subtract(product(trans(ys[0]),ys[0]),dyadic(np.eye(sl.stop-sl.start))))
        floor-=sum(rho**i*fro(y) for i,y in enumerate(ys[1:],1))
        val,exact=bb[-1],bs[-1]
        for b,be in zip(reversed(bb[:-1]),reversed(bs[:-1]),strict=True):
            val=b+z*val
            exact=add(be,scale(exact,F(z)))
        sym=(val+val.T)*.5
        mu,em=spectrum(dyadic(sym),sym)
        sep=out[sl.stop]-mu[-1]
        if sl.start:
            sep=min(sep,mu[0]-out[sl.start-1])
        sep-=eo+em+eta*upper(v)+fro(subtract(exact,dyadic(sym)))
        sep-=eta*sum(i*rho**(i-1)*fro(b) for i,b in enumerate(bs[1:],1))
        assert min(floor,sep)>0
        caps.append(num/(floor*sep))
    caps.append(2*caps[0]+caps[1])
    assert all(x<=F(y)<F(1,10**6) for x,y in zip(caps,cell['caps'],strict=True))
    return list(map(str,caps))


def main():
    ts=grid()*10
    for prefix,length in [('results',10),('transfer',16),('checked',16),('fences',4)]:
        record=json.loads((HERE/f'projector-{prefix}.json').read_bytes())
        for file,h in record.get('hashes',{}).items():
            assert sha256((HERE/file).read_bytes()).hexdigest()==h
        times='projector-times' if prefix=='results' else f'projector-{prefix}-times'
        with gzip.open(HERE/(times+'.json.gz'),'rt') as f:
            raw=json.load(f)
        cases_raw=raw['cases']
        assert np.array_equal(ts,raw['grid']) and set(cases_raw)==set(record['cases'])
        assert len(cases_raw)==length
        for name,runs in cases_raw.items():
            c=record['cases'][name]
            assert stats([runs])==c['stats'] and len(runs)==record['rounds']
            for run in runs:
                assert all(len(m['query'])==len(ts) and np.isfinite(m['query']).all() for m in run.values())
            if prefix=='checked':
                for m in ('graph','snapshots'):
                    ins=c['checks'][m]
                    assert ins['ends'][-1]==SPAN and np.all(np.diff([-SPAN]+ins['ends'])>0)
                    assert len(ins['proof'])==len(ins['ends']) and max(ins['empirical'])<BUDGET
                    assert all(q is None or max(map(F,q['bounds']))<F(1,10**6) for q in ins['proof'])
        for tag,v in record.get('groups',{}).items():
            cohort=[cases_raw[n] for n,c in record['cases'].items() if c.get('tag',c.get('group'))==tag]
            assert stats(cohort)==v
    data=json.loads((HERE/'projector-fences.json').read_bytes())['cases']
    result={}
    for _,name,p,_ in [*cases(),*half_field()]:
        if name not in data:
            continue
        c=data[name]
        candidates=[]
        for l,r,cells in zip([-SPAN]+c['ends'][:-1],c['ends'],c['proofs'],strict=True):
            if cells is None:
                continue
            assert cells[0]['lo']==-1 and cells[-1]['hi']==1
            assert all(a['hi']==b['lo'] for a,b in zip(cells,cells[1:]))
            for cell in cells:
                cap=max(map(F,cell['caps']))
                assert 0<=cap<F(1,10**6) and cell['lo']<cell['hi']
                candidates.append((cap,l,r,cell))
        if candidates:
            _,l,r,cell=max(candidates,key=lambda x:x[0])
            result[name]=dict(parent=[l,r],cell=cell,replay=replay(p,l,r,cell))
    (HERE/'projector-fence-replay.json').write_text(json.dumps(result,indent=2)+'\n')
    print('All timing summaries and fine-cell replays passed.')


if __name__=='__main__':
    main()
