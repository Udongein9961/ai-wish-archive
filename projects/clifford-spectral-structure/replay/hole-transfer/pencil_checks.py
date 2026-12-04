"""Continuum audit and diagnostics for scalar witnesses and joint level blocks."""
from fractions import Fraction as F
import json
from quadratic_checks import (HERE,WIDTH,add,scale,subtract,product,trans,upper,dyadic,
                              coefficients,audit,coverage,field_inputs,full,np)
from quadratic_curve import RepairedCurve,SubspaceCurve
from quadratic_curve import coefficients as floating_coefficients
from spectral_curve import UNIT,LIMIT
from cluster_pencil import ClusterPencil,FixedPencil,CenterPencil
from pointgroup import PointGroup


def audit_blocks(bank):
    h,v,eye=map(dyadic,(bank.h,bank.v,np.eye(len(bank.h))))
    records=[]
    lo=-F(bank.width)
    for end,s in zip(bank.ends,bank.segments,strict=True):
        hi=F(end)
        assert hi>lo
        row=dict(lo=float(lo),hi=end)
        if s is None:
            row['direct']=True
        else:
            assert (lo,hi)==(F(s.lo),F(s.hi))
            assert sorted(np.concatenate(s.groups))==list(range(len(bank.h)))
            m=list(map(dyadic,s.matrices))
            q=list(map(dyadic,s.vectors))
            tags=np.empty(len(bank.h),int)
            for j,g in enumerate(s.groups):
                tags[g]=j
            for a in s.matrices:
                assert np.array_equal(a,a.T) and not a[tags[:,None]!=tags].any()
            res=[]
            for t,d,u in zip((lo,(lo+hi)/2,hi),m,q,strict=True):
                res.append(upper(subtract(product(add(h,scale(v,t)),u),product(u,d))))
            q1,q2=coefficients(q)
            d1,d2=coefficients(m)
            cubic=subtract(scale(product(v,q2),(hi-lo)/2),add(product(q1,d2),product(q2,d1)))
            num=F(5,4)*max(res)+F(2,5)*upper(cubic)+upper(product(q2,d2))/4
            floor=1-upper(subtract(product(trans(q[1]),q[1]),eye))-upper(q1)-upper(q2)
            assert floor>0
            reserve=F(1,2**46)*(1+abs(F(bank.e))+sum(upper(a) for a in (m[1],d1,d2)))
            cap=num/floor+reserve
            assert cap<F(1,10**9)
            row.update(rationalUpper=str(cap),upper=float(cap),sizes=list(map(len,s.groups)))
        records.append(row)
        lo=hi
    assert lo==F(bank.width)
    return records


def fixed_cap(bank):
    z=dyadic(bank.basis)
    n=len(bank.h)
    tags=np.empty(n,int)
    for i,g in enumerate(bank.groups):
        tags[g]=i
    h,v=map(dyadic,(bank.h,bank.v))
    d,ds=[dyadic(m*(tags[:,None]==tags)) for m in bank.transformed]
    floor=1-upper(subtract(product(trans(z),z),dyadic(np.eye(n))))
    assert floor>0
    bound=max(upper(subtract(product(add(h,scale(v,t)),z),product(z,add(d,scale(ds,t)))))
              for t in (-bank.width,bank.width))/floor
    assert bound<F(1,10**9)
    return dict(sizes=list(map(len,bank.groups)),rationalUpper=str(bound),upper=float(bound))


def control():
    bank=object.__new__(ClusterPencil)
    bank.h=np.array([[0.,3e-8],[3e-8,0.]])
    bank.v=np.diag([1.,-1.])
    bank.e=0.
    bank.construct(.001)
    proof=audit_blocks(bank)
    peak=max(abs(bank.values(t,0)-np.linalg.eigvalsh(bank.h+t*bank.v)).max()
             for t in np.linspace(-.001,.001,2049))
    assert peak<1e-9
    return dict(proof=proof,coverage=coverage(bank),maxError=float(peak))


def witness_ablation(bank):
    """Keep the old leaves and level coefficients; vary witness and residual norm separately."""
    norm=np.linalg.norm
    n=len(bank.h)
    pad=16*n*np.sqrt(n)*UNIT*(norm(bank.h)+bank.width*norm(bank.v)+1.)
    caps=[]
    lo=-bank.width
    for hi,seg in zip(bank.ends,bank.segments,strict=True):
        mid=(lo+hi)*.5
        def node(t):
            h=bank.h+t*bank.v
            d,q=np.linalg.eigh(h)
            return d,q,norm(h@q-q*d),norm(q.T@q-np.eye(n))
        d,q,rm,orth=node(mid)
        a,u,rl,_=bank.align_node(q,node(lo),lo)
        b,w,rr,_=bank.align_node(q,node(hi),hi)
        d1,d2=floating_coefficients(a,d,b)
        q1,q2=floating_coefficients(u,q,w)
        if seg is not None:
            assert all(np.array_equal(s,t) for s,t in zip((d,d1,d2),(seg.values[1],seg.first,seg.second)))
        h1=((hi-lo)*.5)*bank.v
        c=h1@q2-q1*d2-q2*d1
        k=-q2*d2
        gap=d[:,None]-d
        y=-q@((q.T@c)*np.divide(1.,gap,out=np.zeros_like(gap),where=abs(gap)>LIMIT))
        floor=1-orth-12*n*n*UNIT-norm(q1)-norm(q2)
        rounding=64*UNIT*(max(abs(z).max() for z in (a,d,b))+abs(bank.e)+1.)
        tests={}
        for order,tag in (('fro','frobenius'),(2,'spectral')):
            for refine in (False,True):
                corr=y if refine else np.zeros_like(y)
                den=floor-.385*norm(corr)
                num=(1.25*max(rm,rl,rr)+.385*norm(c+(bank.h+mid*bank.v)@corr-corr*d,order)
                     +.25*norm(k+h1@corr-corr*d1,order)+.385*norm(corr*d2,order)+pad*(1+norm(corr)))
                tests[tag+('_corrected' if refine else '_plain')]=num/den+rounding if den>0 else None
        caps.append(dict(lo=lo,hi=hi,bounds=tests))
        lo=hi
    return caps


def main():
    records=[]
    width=10*WIDTH
    for p,v,digest in field_inputs():
        old=SubspaceCurve(p,width,direction=v)
        corrected=RepairedCurve(p,width,direction=v)
        blocks=ClusterPencil(p,width,direction=v)
        known=PointGroup(p,v,width,'ao8/csf')
        fixed=FixedPencil(p,width,direction=v)
        center=CenterPencil(p,width,direction=v)
        banks=dict(old=old,corrected=corrected,blocks=blocks,fixed=fixed,center=center,pointGroup=known)
        error={k:0. for k in banks}
        for t in np.linspace(-width,width,257):
            ref=full(p['h']+t*v,p['g'],p['e'],5,1)
            for k,bank in banks.items():
                error[k]=max(error[k],float(abs(bank.values(t,p['e'])-ref).max()))
        assert max(e for k,e in error.items() if k!='pointGroup')<1e-9
        row=dict(r=p['r'],sha256=digest,maxError=error,old=coverage(old),scalar=coverage(corrected),
                 blocks=coverage(blocks),scalarProof=audit(corrected),blockProof=audit_blocks(blocks),
                 native=fixed_cap(fixed),center=fixed_cap(center))
        assert old.ends==corrected.ends
        if p['r'] in (2.4,3.):
            row['ablation']=witness_ablation(corrected)
            row['pilot']={}
            for threshold in (.01,.003,.001,.0003,.0001):
                class Pilot(ClusterPencil):
                    mixing=threshold
                probe=Pilot(p,width,direction=v)
                row['pilot'][str(threshold)]=dict(**coverage(probe),
                    largest=max((max(map(len,s.groups)) for s in probe.segments if s),default=0))
        records.append(row)
    (HERE/'pencil-checks.json').write_text(json.dumps(dict(field=records,control=control()),
                                                   indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
