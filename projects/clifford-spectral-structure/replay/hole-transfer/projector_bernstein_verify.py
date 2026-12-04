"""Independent rational replay of Bernstein certificates, dispatch, and paired costs."""
from bisect import bisect_left
from fractions import Fraction as F
from math import comb,lcm
import gzip
import json
import numpy as np
from projector_lazy_bench import HERE
from projector_bernstein_bench import cases
from projector_bernstein_origin import origins
from projector_fallback_select import select_cases,trial
from projector_bernstein import Bernstein,RADIUS
from projector_bench import grid,stats,axial_dipole,reference
from projector_two_sided import INTERVALS,ENDS,CLUSTERS,build_moving
from projector_response import SPAN,assemble
from projector_two_sided_verify import endpoint,scalar
from projector_two_sided_bench import errors
from projector_verify import fro
from curve_checks import sqrt_upper
from quadratic_checks import dyadic,add,subtract,product,trans,scale
from projector_fast_audit import residual_coefficients


def bernstein(poly,l,r):
    # Independent derivation: substitute x=l+(r-l)u, then elevate u^k to degree d.
    d=len(poly)-1
    for i in range(d+1):
        weights=[sum(F(comb(i,k)*comb(j,k),comb(d,k))*l**(j-k)*(r-l)**k
                     for k in range(min(i,j)+1)) for j in range(d+1)]
        co=[w/(1<<p[1]) for w,p in zip(weights,poly,strict=True)]
        den=lcm(*(a.denominator for a in co))
        mat=sum(p[0]*(int(a*den)) for a,p in zip(co,poly,strict=True) if a)
        if isinstance(mat,int):
            mat=np.zeros_like(poly[0][0])
        yield mat,den


def replay(h,v,left,right,cell,pieces,chart=None,outer_interval=None,weyl=False):
    train=[np.linalg.eigh(h+t*v) for t in (left,right)]
    a,models=build_moving(h,v,left,right,train,3) if chart is None else chart
    mid,width,shift=map(F,(a['mid'],a['width'],a['shift']))
    he,ve=dyadic(h),dyadic(v)
    hc=add(he,scale(ve,mid))
    step=scale(subtract(ve,dyadic(float(shift)*np.eye(len(h)))),width)
    start=RADIUS*F(2*cell-pieces,pieces)
    end=RADIUS*F(2*(cell+1)-pieces,pieces)
    ol,orr=outer_interval if outer_interval is not None else (left,right)
    outer_train=train if outer_interval is None else [np.linalg.eigh(h+t*v) for t in (ol,orr)]
    spectral=[endpoint(he,ve,t,node) for t,node in zip((ol,orr),outer_train,strict=True)]
    if weyl:
        ints,bits=ve
        diagonal=ints.diagonal()
        radius=abs(ints).sum(axis=1)-abs(diagonal)
        rates=(F(int((diagonal-radius).min()),1<<bits),F(int((diagonal+radius).max()),1<<bits))
    caps=[]
    for sl,(yp,bp) in zip(CLUSTERS,models,strict=True):
        ys,bs=list(map(dyadic,yp)),list(map(dyadic,bp))
        ident=dyadic(np.eye(sl.stop-sl.start))
        basis=dyadic(train[0][1][:,sl])
        gram=fro(subtract(product(trans(basis),basis),ident))
        defects=[product(trans(basis),y) for y in ys]
        defects[0]=subtract(defects[0],ident)
        floor=(1-sum(RADIUS**j*fro(z) for j,z in enumerate(defects)))/(1+gram)
        rem=list(residual_coefficients(hc,step,ys,bs,dyadic(np.zeros_like(yp[0])),product,add,subtract))
        num=max(sqrt_upper(F(int((m*m).sum()),den**2)) for m,den in bernstein(rem,start,end))
        j=sl.stop
        ll=dyadic(outer_train[0][1][:,:j])
        ll0=dyadic(outer_train[0][1][:,:1])
        outer=[]
        for side,(d,u) in enumerate(outer_train):
            node,orth,err,_=spectral[side]
            q=dyadic(u[:,:j])
            defect=fro(subtract(q,product(ll,product(trans(ll),q)))) if side else F(0)
            angle=min(F(1),defect+orth)
            lower=F(d[j])-(F(d[j])-F(d[0]))*angle**2-err
            upper=scalar(product(trans(ll0),product(node,ll0)))/scalar(product(trans(ll0),ll0))
            outer.append((lower,upper))
        low_gaps=[[] for _ in range(3 if weyl else 1)]
        high_gaps=[[] for _ in low_gaps]
        for k,(m,den) in enumerate(bernstein(bs,start,end)):
            z=start+(end-start)*F(k,len(bs)-1)
            t=mid+width*z
            alpha=(t-F(ol))/(F(orr)-F(ol))
            lo,hi=((1-alpha)*outer[0][k]+alpha*outer[1][k]-width*z*shift for k in (0,1))
            twice=m+m.T
            diag=np.diag(twice)
            off=abs(twice).sum(axis=1)-abs(diag)
            mx=F(int((diag+off).max()),2*den)
            mn=F(int((diag-off).min()),2*den)
            low_gaps[0].append(lo-mx)
            high_gaps[0].append(mn-hi)
            if weyl:
                for side,s in enumerate((ol,orr)):
                    dt=t-F(s)
                    vmin,vmax=rates if side==0 else rates[::-1]
                    d=outer_train[side][0]
                    err=spectral[side][2]
                    lo=F(d[j])-err+dt*vmin-width*z*shift
                    hi=F(d[0])+err+dt*vmax-width*z*shift
                    low_gaps[side+1].append(lo-mx)
                    high_gaps[side+1].append(mn-hi)
        gap=max(min(g) for g in low_gaps)
        if sl.start:
            gap=min(gap,max(min(g) for g in high_gaps))
        assert min(floor,gap)>0
        caps.append(num/(floor*gap))
    return caps


def audit_files():
    records={}
    for stem in ('projector-lazy','projector-bernstein','projector-bernstein-origin','projector-fallback-select'):
        report=json.loads((HERE/(stem+'.json')).read_bytes())
        with gzip.open(HERE/(stem+'-times.json.gz'),'rt') as f:
            raw=json.load(f)
        ts=grid()*10
        assert np.array_equal(raw['grid'],ts)
        for n,c in report['cases'].items():
            runs=raw['cases'][n]
            assert len(runs)==report['rounds'] and stats([runs])==c['stats']
            assert all(len(m['query'])==2049 and min(m['query'])>0 and np.isfinite(m['query']).all()
                       for row in runs for m in row.values())
            for mode,detail in c['methods'].items():
                if 'certificates' not in detail:
                    continue
                cert=detail['certificates']
                ok=np.array(cert['enabled'])
                caps=np.array(cert['caps'])
                assert np.all((2*caps[:,:,0]+caps[:,:,1])[ok]<1e-6)
                ids=np.searchsorted(cert['ends'],ts)
                assert detail['routes']==['moving' if ok[i,bisect_left(cert['cuts'][i],t)] else 'direct'
                                           for t,i in zip(ts,ids,strict=True)]
            if stem=='projector-lazy':
                old=json.loads((HERE/'projector-interior.json').read_bytes())['cases'][n]
                hits=set(old['methods']['pod25']['accepted'])
                m=c['methods']['lazy25']
                active=set(c['methods']['frozen']['accepted'])
                assert m['trained']==sorted(set(range(64))-active)
                assert m['routes']==['moving' if bisect_left(ENDS,t) in active else 'snapshot' if k in hits else 'direct'
                                     for k,t in enumerate(ts)]
        records[stem]=report['cases']
    return records


def main():
    records=audit_files()
    archive=records['projector-bernstein']
    origin=records['projector-bernstein-origin']
    selector=records['projector-fallback-select']
    result={}
    data={n:(p,o) for n,p,o,_ in cases()}
    data.update({n:(p,axial_dipole(p,n)[0]) for n,p in origins()})
    data.update({n:(p,o) for n,p,o in select_cases()})
    unsafe=json.loads((HERE/'projector-two-sided.json').read_bytes())['cases']
    for name,(p,o) in data.items():
        m=dict(archive.get(name,{}).get('methods',{}))
        if name in origin:
            m['origin4']=origin[name]['methods']['fixed4']
        m['selectLocalControl']=selector[name]['methods']['fixed4']
        h,v=assemble(p)
        checks={}
        for mode,info in m.items():
            if 'certificates' not in info:
                continue
            c=info['certificates']
            caps=np.array(c['caps'])
            enabled=np.array(c['enabled'])
            if name in unsafe:
                forbidden=unsafe[name]['forced']['hermite7']['failures']
                if len(enabled)==64:
                    assert all(info['routes'][i]=='direct' for i in forbidden)
            values=2*caps[:,:,0]+caps[:,:,1]
            j,k=np.unravel_index(np.argmax(np.where(enabled,values,-1.)),enabled.shape)
            left=([-SPAN]+c['ends'][:-1])[j]
            right=c['ends'][j]
            rb=replay(h,v,left,right,int(k),caps.shape[1])
            assert all(q<=F(x) for q,x in zip(rb,caps[j,k],strict=True))
            checks[mode]=dict(leaf=int(j),cell=int(k),exact=list(map(str,rb)),upper=float(2*rb[0]+rb[1]))
        # Test both neighboring floating-point inputs around every internal binary cut.
        bank=Bernstein(h,v,o,4,True,True)
        edges=set([*bank.ends[:-1],*(t for row in bank.cuts for t in row)])
        points=sorted({s for t in edges for s in (np.nextafter(t,-np.inf),t,np.nextafter(t,np.inf))
                       if -SPAN<=s<=SPAN})
        for i,(l,r) in enumerate(zip([-SPAN]+bank.ends[:-1],bank.ends,strict=True)):
            a=bank.rows[i][0]
            for j,t in enumerate(bank.cuts[i],1):
                exact=F(a['mid'])+F(a['width'])*RADIUS*F(2*j-4,4)
                assert F(t)<=exact<F(np.nextafter(t,np.inf))
        refs=reference(p,points,o)
        peak=np.max([errors(bank.values(t),ref) for t,ref in zip(points,refs,strict=True)],axis=0)
        assert max(peak)<1e-6
        selected=selector[name]['methods']['select']['routes']
        _,cap=trial(h,v,True)
        if cap is not None and max(cap)<F(1,10**6):
            assert set(selected)=={'global'}
        else:
            assert selected==selector[name]['methods']['fixed4']['routes']
        result[name]=dict(proofs=checks,edgeCount=len(points),edgePeak=peak.tolist(),
                          globalTrial=None if cap is None else list(map(str,cap)))
        print(name,flush=True)
    (HERE/'projector-bernstein-replay.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    main()

