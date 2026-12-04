"""Replay timing, unsafe-point exclusions and selected endpoint proofs using integer products."""
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
import numpy as np
from projector_bench import HERE,cases,grid,stats
from projector_transfer import half_field
from projector_gap_reuse import LIMIT,PAD,mesh
from projector_response import SPAN,CLUSTERS,assemble,root_anchor,graph_model
from projector_verify import fro,spectrum
from projector_fast_audit import residual_coefficients
from projector_origin_bench import quarter_origin
from quadratic_checks import dyadic,product,trans,add,subtract,scale


def endpoint_replay(p,j,cert):
    h,v=assemble(p)
    assert np.array_equal(h,h.T) and np.array_equal(v,v.T)
    lo,hi=list(mesh(-SPAN,SPAN,6))[j]
    a=root_anchor(h,v,(lo+hi)*.5,(hi-lo)*.5)
    radius=1+PAD
    assert max(abs(F(t)-F(a['mid']))/F(a['width']) for t in (lo,hi))<=radius
    h0=add(dyadic(h),scale(dyadic(v),F(a['mid'])))
    step=scale(subtract(dyadic(v),dyadic(a['shift']*np.eye(len(v)))),F(a['width']))
    s=a['u'].T@(a['step']@a['u'])
    tests=iter(cert['tests'])
    residuals=[]
    for sl,budget in zip(CLUSTERS,[LIMIT/4,LIMIT*49/100],strict=True):
        yy,bb=graph_model(a['d'],a['u'],s,sl,4)
        y,b=list(map(dyadic,yy)),list(map(dyadic,bb))
        rem=residual_coefficients(h0,step,y,b,dyadic(np.zeros_like(yy[0])),product,add,subtract)
        num=sum(radius**i*fro(x) for i,x in enumerate(rem))
        floor=1-fro(subtract(product(trans(y[0]),y[0]),dyadic(np.eye(sl.stop-sl.start))))
        floor-=sum(radius**i*fro(x) for i,x in enumerate(y[1:],1))
        assert floor>0
        tail=sum(radius**i*fro(x) for i,x in enumerate(b[2:],2))
        for z in (-radius,radius):
            line=add(b[0],scale(b[1],z))
            approx=bb[0]+float(z)*bb[1]
            sym=(approx+approx.T)*.5
            d,e=spectrum(dyadic(sym),sym)
            margin=e+fro(subtract(line,dyadic(sym)))+tail+num/(floor*budget)
            for start,stop,sign in [(sl.stop,len(h),1)]+([(0,sl.start,-1)] if sl.start else []):
                zp,i,k,sg,q=next(tests)
                assert (F(zp),i,k,sg)==(z,start,stop,sign)
                assert F(q)>=d[-1]+margin if sign==1 else F(q)<=d[0]-margin
                exact=subtract(add(h0,scale(step,z)),dyadic(q*np.eye(len(h))))
                basis=dyadic(a['u'][:,start:stop])
                m=scale(product(trans(basis),product(exact,basis)),F(sign))
                pad=2.**-26
                mat=subtract(m,dyadic(pad*np.eye(stop-start)))
                arr,bits=mat
                factor=dyadic(np.linalg.cholesky(np.ldexp(arr.astype(float),-bits)))
                err=fro(subtract(mat,product(factor,trans(factor))))
                assert err<F(pad)
                residuals.append(float(err))
    assert len(residuals)==6 and next(tests,None) is None
    return max(residuals)


def main():
    r=json.loads((HERE/'projector-reuse.json').read_bytes())
    with gzip.open(HERE/'projector-reuse-times.json.gz','rt') as f:
        raw=json.load(f)
    assert np.array_equal(raw['grid'],grid()*10)
    assert all(sha256((HERE/k).read_bytes()).hexdigest()==v for k,v in r['hashes'].items())
    report={}
    for _,name,p,_ in [*cases(),*half_field()]:
        if name not in r['cases']:
            continue
        c=r['cases'][name]
        runs=raw['cases'][name]
        assert len(runs)==5 and stats([runs])==c['stats']
        for run in runs:
            assert all(len(m['query'])==2049 and min(m['query'])>0 for m in run.values())
        for m in c['methods'].values():
            assert not {j for _,j in c['forcedFailures']}.intersection(m.get('accepted',[]))
        b=c['methods']['batch']
        if b['accepted']:
            # Select the accepted leaf with the largest independently observed error.
            j=max(b['accepted'],key=lambda j:c['forcedPeakByLeaf'][j])
            report[name]=dict(interval=j,observed=c['forcedPeakByLeaf'][j],
                              choleskyError=endpoint_replay(p,j,b['proofs'][j]))
    origin=json.loads((HERE/'projector-origin.json').read_bytes())['cases']
    with gzip.open(HERE/'projector-origin-times.json.gz','rt') as f:
        rerun=json.load(f)
    assert np.array_equal(raw['grid'],rerun['grid'])
    for name,p in [(n,p) for _,n,p,_ in half_field() if '2.1@' in n]+list(quarter_origin()):
        c=origin[name]
        assert c['directionHash']==sha256(p['direction'].tobytes()).hexdigest()
        runs=rerun['cases'][name]
        assert len(runs)==7 and stats([runs])==c['stats']
        assert all(len(m['query'])==2049 and min(m['query'])>0 for run in runs for m in run.values())
        for m in ('batch','repair'):
            acc=c['methods'][m]['accepted']
            assert not set(acc).intersection(j for _,j in c['forcedFailures'])
        b=c['methods']['batch']
        if name in report:
            assert c['modelHash']==r['cases'][name]['modelHash']
        elif b['accepted']:
            j=max(b['accepted'],key=lambda j:c['forcedPeakByLeaf'][j])
            report[name]=dict(interval=j,observed=c['forcedPeakByLeaf'][j],
                              choleskyError=endpoint_replay(p,j,b['certificates'][j]))
    (HERE/'projector-reuse-replay.json').write_text(json.dumps(report,indent=2)+'\n')
    print('Timing, hashes, unsafe-point exclusion and selected dyadic endpoint proofs passed.')


if __name__=='__main__':
    main()

