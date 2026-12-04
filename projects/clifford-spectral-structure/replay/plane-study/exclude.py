"""Global negative certificate for spatial involutions of a (1,1) Hamiltonian."""
from fractions import Fraction
from itertools import combinations
from math import gcd,isqrt
import json
from data import HERE,cases,np
from proof import TOL,integer_h,integers
from planes import sector_indices


def rational_frame(eigenvectors):
    work=eigenvectors.copy()
    frame=np.eye(6,dtype=object)
    den=1
    for i in range(5):
        v=np.zeros(6)
        v[i:]=work[i:,i]
        v[i]+=np.copysign(np.linalg.norm(v[i:]),v[i])
        w=integers(v)
        d=w@w
        m=d*np.eye(6,dtype=object)-2*np.outer(w,w)
        frame=frame@m;den*=d
        common=gcd(den,*frame.ravel())
        frame//=common;den//=common
        work=(m.astype(float)/float(d))@work
    assert np.array_equal(frame.T@frame,den**2*np.eye(6,dtype=object))
    return frame,den


def exclusion(case):
    h,hd=integer_h(case)
    a=sum(h.reshape(6,6,6,6)[:,b,:,b] for b in range(6))
    _,v=np.linalg.eigh(np.array((a-a[0,0]*np.eye(6,dtype=object))/hd,float))
    q,d=rational_frame(v)
    aq=q.T@a@q;ad=hd*d*d
    diag=aq.diagonal()
    rho=Fraction(max(abs(aq-np.diag(diag)).sum(1)),ad)
    if len(set(diag))<6: return dict(certified=False,reason='repeated diagonal')
    inverse_gaps=max(sum(Fraction(ad,abs(x-y)) for y in diag if y!=x) for x in diag)
    u=np.kron(q,q)
    hh=u.T@h@u;den=hd*d**4
    # Shift by the midpoint of the lower and upper Gershgorin bounds.
    radius=abs(hh).sum(1)-abs(hh.diagonal())
    left=min(hh.diagonal()-radius);right=max(hh.diagonal()+radius)
    norm=Fraction(right-left,2*den)
    templates={}
    for rank in (1,2,3):
        bounds=[]
        for mask in combinations(range(6),rank):
            if rank==3 and 0 not in mask: continue
            pos,neg=sector_indices(mask)
            cross=hh[np.ix_(pos,neg)]
            squares=cross*cross
            leak=Fraction(isqrt(max(max(squares.sum(0)),max(squares.sum(1)))),den)
            cross_gaps=max(sum(Fraction(ad,abs(diag[i]-diag[j])) for j in range(6)
                               if (i in mask)!=(j in mask)) for i in range(6))
            bounds.append((leak,cross_gaps))
        templates[rank]=bounds
    def excluded(e,bounds):
        t=(6*e+rho)*inverse_gaps
        # Weyl pairs sorted diagonal entries with 0s and 1s. From P^2=P,
        # |Pii - nearest bit| <= 2*sum(j!=i)|Pij|^2 when t<1/2.
        if t>=Fraction(1,2): return False
        global_distance=t+2*t*t
        for leak,cross_gaps in bounds:
            distance=global_distance
            if t<Fraction(1,4):
                # All principal angles are < pi/4; ||P-P0|| <= 2 ||P0 P (I-P0)||.
                distance=min(distance,2*(6*e+rho)*cross_gaps)
            if leak<=e+4*norm*distance: return False
        return True
    lower={}
    for rank,bounds in templates.items():
        lo=Fraction(0);hi=Fraction(1,100)
        for _ in range(54):
            mid=(lo+hi)/2
            if excluded(mid,bounds): lo=mid
            else: hi=mid
        lower[rank]=[lo.numerator,lo.denominator]
    return dict(certified=all(Fraction(*b)>TOL for b in lower.values()),lower=lower,
                base={k:float(min(v)[0]) for k,v in templates.items()},rho=float(rho))


if __name__=='__main__':
    out=[]
    for name,p,z in cases(True):
        if name=='FeS':
            result=exclusion(z)
            out.append(dict(name=name,point=p,**result))
            print(p,result['certified'],[round(float(Fraction(*v))/1e-10,2) for v in result['lower'].values()])
    (HERE/'exclusions.json').write_text(json.dumps(out,indent=1)+'\n')
