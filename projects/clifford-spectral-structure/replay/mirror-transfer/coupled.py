"""Full six-orbital transfer: synchronize the mirror axes of two pi doublets in N2."""
from source_windows import HERE,np,BUDGET
from axes import FOURIER,ANGLES,commutator
from fractions import Fraction
from itertools import combinations
from time import perf_counter_ns
import hashlib
import json
import random
import re


def load():
    root=HERE.parent/'orbital-scan'
    manifest={x['path']:x['sha256'] for x in json.loads((root/'sources.json').read_bytes())}
    for f in sorted((root/'raw/bqc').glob('n2_cc*/inputs/source_integrals.npz')):
        assert hashlib.sha256(f.read_bytes()).hexdigest()==manifest[f.relative_to(root).as_posix()]
        with np.load(f,allow_pickle=False) as z:
            pairs=[list(ij) for ij in combinations(range(6),2)
                   if abs(np.diff(z['active_hf_orbital_energies'][list(ij)])[0])<1e-4]
            yield dict(point=float(re.search(r'_r([0-9p]+)',str(f))[1].replace('p','.')),
                       pairs=pairs,h=z['one_body_integrals'],g=z['two_body_integrals'],e=float(z['core_constant']),
                       c=z['active_mo_coeff'],s=z['ao_overlap'],labels=z['ao_labels'].tolist())


def assemble(z,exact=False):
    h,g=z['h'],z['g']
    if exact:
        h=np.vectorize(Fraction,otypes=[object])(h);g=np.vectorize(Fraction,otypes=[object])(g)
    eye=np.eye(6,dtype=int)
    # Distinguishable alpha and beta determinants in the one-alpha, one-beta sector.
    k=np.kron(h,eye)+np.kron(eye,h)+g.transpose(0,2,1,3).reshape(36,36)
    ident=Fraction(z['e']) if exact else z['e']
    k=k+ident*np.eye(36,dtype=int)
    return (k+k.T)/2


def lifted(pairs,co,si):
    r=np.eye(6,dtype=object if isinstance(co,Fraction) else float)
    p,q=pairs
    r[p[1],p[1]]=-1
    r[np.ix_(q,q)]=[[co,si],[si,-co]]
    if r.dtype==object: r=np.vectorize(Fraction,otypes=[object])(r)
    return np.kron(r,r)


def recover(h,pairs):
    hc=h-h[0,0]*np.eye(36)
    samples=np.array([commutator(hc,lifted(pairs,np.cos(2*t),np.sin(2*t))).ravel() for t in ANGLES])
    c=FOURIER@samples
    k=np.argmax(np.linalg.norm(c[1:],axis=0))
    v,a,b,p,q=c[:,k]
    poly=np.array([(p-1j*q)/2,(a-1j*b)/2,v,(a+1j*b)/2,(p+1j*q)/2])
    roots=np.roots(np.trim_zeros(poly,'f'))
    best=(float('inf'),0.)
    for root in roots:
        if abs(root)<1e-12: continue
        phi=float(np.angle(root))
        for _ in range(4):
            cs,sn=np.cos(phi),np.sin(phi);two,st=np.cos(2*phi),np.sin(2*phi)
            y=np.array([1,cs,sn,two,st])@c
            dy=np.array([0,-sn,cs,-2*st,2*two])@c
            denom=dy@dy
            if denom<1e-25: break
            step=float(np.clip(dy@y/denom,-.25,.25));phi-=step
            if abs(step)<1e-15: break
        t=float(np.tan(phi/2))
        r=lifted(pairs,(1-t*t)/(1+t*t),2*t/(1+t*t))
        value=float(np.linalg.norm(commutator(hc,r),np.inf)/2)
        if value<best[0]: best=value,t
    return best


def ao_matrices(z):
    # Molecular axis z. First reflect y->-y, then use x<->y for the orthogonal harmonic.
    names=z['labels']; signs=np.array([-1 if s.split()[-1].endswith(('py','dxy','dyz')) else 1 for s in names])
    index={s.strip():i for i,s in enumerate(names)}
    swap=np.zeros((len(names),len(names)))
    for i,text in enumerate(names):
        text=text.strip()
        for left,right in [('px','py'),('dxz','dyz')]:
            if text.endswith(left): dest=text[:-len(left)]+right;break
            if text.endswith(right): dest=text[:-len(right)]+left;break
        else: dest=text
        swap[index[dest],i]=-1 if text.endswith('dx2-y2') else 1
    c=z['c'];s=z['s'];r0=c.T@s@(signs[:,None]*c);r1=c.T@s@swap@c
    return (r0+r0.T)/2,(r1+r1.T)/2


def ao_mirror(z):
    r0,r1=ao_matrices(z)
    p,q=z['pairs'];ix=np.ix_(p,p)
    co=(r0[ix][0,0]-r0[ix][1,1])/2
    si=(r1[ix][0,0]-r1[ix][1,1])/2
    mag=np.hypot(co,si);co/=mag;si/=mag
    out=(co*r0+si*r1)[np.ix_(q,q)]
    return float(np.arctan2(out[0,1]+out[1,0],out[0,0]-out[1,1]))


def laboratory(z,h,find):
    r0,r1=ao_matrices(z)
    sigma=np.eye(6);idx=sum(z['pairs'],[]);sigma[idx,idx]=0
    a,b=r0-sigma,r1-sigma
    hc=h-h[0,0]*np.eye(36)
    def evaluate(phi):
        r=sigma+a*np.cos(phi)+b*np.sin(phi)
        leak=commutator(hc,np.kron(r,r))
        return r,np.r_[(r@r-np.eye(6)).ravel(),leak.ravel()]
    phis=[0.,np.pi/2]
    if find:
        cs=FOURIER@np.array([evaluate(2*t)[1] for t in ANGLES])
        center,x,y,p,q=cs[:,np.argmax(np.linalg.norm(cs[1:],axis=0))]
        poly=[(p-1j*q)/2,(x-1j*y)/2,center,(x+1j*y)/2,(p+1j*q)/2]
        for root in np.roots(np.trim_zeros(poly,'f')):
            if abs(root)<1e-12: continue
            phi=float(np.angle(root))
            for _ in range(5):
                u,v=np.cos(phi),np.sin(phi);u2,v2=np.cos(2*phi),np.sin(2*phi)
                f=np.array([1,u,v,u2,v2])@cs
                df=np.array([0,-v,u,-2*v2,2*u2])@cs
                denom=df@df
                if denom<1e-25: break
                step=float(np.clip(f@df/denom,-.25,.25));phi-=step
                if abs(step)<1e-15: break
            phis.append(phi)
    candidates=[]
    for phi in phis if find else [0.]:
        r,_=evaluate(phi);vals,vec=np.linalg.eigh(r)
        metric=float(max(abs(abs(vals)-1)))
        sign=np.sign(vals);o=(vec*sign)@vec.T
        score=float(np.linalg.norm(commutator(hc,np.kron(o,o)),np.inf)/2)
        candidates.append((max(metric,score),phi,metric,score,vec,sign))
    return min(candidates,key=lambda trial:trial[0])


def lab_spectrum(h,vec,sign):
    u=np.kron(vec,vec);labels=np.kron(sign,sign);target=u.T@h@u
    return np.sort(abs(np.concatenate([np.linalg.eigvalsh(target[np.ix_(labels==k,labels==k)]) for k in (1,-1)])))


def parts(h,pairs,phi):
    x=phi/2;c,s=np.cos(x),np.sin(x)
    o=np.eye(6);o[np.ix_(pairs[1],pairs[1])]=[[c,-s],[s,c]]
    u=np.kron(o,o);parity=np.ones(6,dtype=int)
    parity[[pairs[0][1],pairs[1][1]]]=-1
    sign=np.kron(parity,parity);m=u.T@h@u
    return [np.linalg.eigvalsh(m[np.ix_(sign==k,sign==k)]) for k in (1,-1)]


def exact_score(h,pairs,t):
    t=Fraction(t)
    r=lifted(pairs,(1-t*t)/(1+t*t),2*t/(1+t*t))
    assert np.array_equal(r@r,np.eye(36))
    c=abs(commutator(h,r));return float(max(c.ravel())/2),float(max(c.sum(1))/2)


def main():
    cases=list(load());records=[];ready=[]
    for z in cases:
        assert len(z['pairs'])==2 and len(set(sum(z['pairs'],[])))==4
        h=assemble(z);q=assemble(z,True);p=z['pairs']
        numeric,t=recover(h,p);phi=ao_mirror(z)
        lb,ub=exact_score(q,p,t)
        ao=exact_score(q,p,np.tan(phi/2));naive=exact_score(q,p,0.)
        vals=parts(h,p,2*np.arctan(t));oracle=parts(h,p,phi)
        split_error=max(float(np.max(abs(a-b))) for a,b in zip(vals,oracle))
        source_error=float(np.max(abs(np.sort(np.concatenate(vals))-np.linalg.eigvalsh(h))))
        fixed_lab=laboratory(z,h,False);searched_lab=laboratory(z,h,True)
        margin=4096*np.finfo(float).eps*np.linalg.norm(h-h[0,0]*np.eye(36),np.inf)
        for trial in (fixed_lab,searched_lab):
            assert set(trial[5])=={-1.,1.}
        z['angle']=phi;z['angleOK']=ao[1]+margin<=BUDGET;ready.append((z,h))
        records.append(dict(point=z['point'],pairs=p,t=t,upper=ub,lower=lb,aoUpper=ao[1],fixedUpper=naive[1],
                            fixedLower=naive[0],oracleT=float(np.tan(phi/2)),blockSpectrumError=split_error,
                            fullSpectrumError=source_error,onlineAccepted=bool(numeric+margin<=BUDGET),
                            labFixed=list(fixed_lab[:4]),labSearch=list(searched_lab[:4]),
                            labFixedAccepted=bool(fixed_lab[0]+margin<=BUDGET),
                            labSearchAccepted=bool(searched_lab[0]+margin<=BUDGET),
                            labOddOrbitals=int(np.sum(fixed_lab[5]<0))))
    # Every arm starts at the native six-orbital integrals. HF pair labels are provided.
    rng=random.Random(12435);timings={}
    for _ in range(15):
        modes=['dense','givenAngle','aoLabels','infer','labFixed','labSearch'];rng.shuffle(modes)
        for mode in modes:
            ts=[]
            for z,_ in ready:
                start=perf_counter_ns();h=assemble(z);p=z['pairs']
                if mode=='dense': spectrum=np.sort(abs(np.linalg.eigvalsh(h)))
                elif mode.startswith('lab'):
                    score,_,metric,_,vec,sign=laboratory(z,h,mode=='labSearch')
                    margin=4096*np.finfo(float).eps*np.linalg.norm(h-h[0,0]*np.eye(36),np.inf)
                    spectrum=lab_spectrum(h,vec,sign) if score+margin<=BUDGET else np.sort(abs(np.linalg.eigvalsh(h)))
                else:
                    if mode=='infer':
                        score,t=recover(h,p)
                        upper=score+4096*np.finfo(float).eps*np.linalg.norm(h-h[0,0]*np.eye(36),np.inf)
                        phi=2*np.arctan(t)
                    else:
                        phi=ao_mirror(z) if mode=='aoLabels' else z['angle']
                        if mode=='givenAngle': upper=0. if z['angleOK'] else np.inf
                        else:
                            hc=h-h[0,0]*np.eye(36)
                            upper=np.linalg.norm(commutator(hc,lifted(p,np.cos(phi),np.sin(phi))),np.inf)/2+4096*np.finfo(float).eps*np.linalg.norm(hc,np.inf)
                    if upper>BUDGET: spectrum=np.sort(abs(np.linalg.eigvalsh(h)))
                    else: spectrum=np.sort(abs(np.concatenate(parts(h,p,phi))))
                ts.append((perf_counter_ns()-start)/1e6)
                assert max(abs(spectrum-np.sort(abs(np.linalg.eigvalsh(h)))))<1.1e-10
            timings.setdefault(mode,[]).append(ts)
    (HERE/'coupled.json').write_text(json.dumps(dict(records=records,times=timings),indent=1)+'\n')
    print([(r['point'],r['upper'],r['aoUpper'],r['fixedLower']) for r in records])


if __name__=='__main__': main()
