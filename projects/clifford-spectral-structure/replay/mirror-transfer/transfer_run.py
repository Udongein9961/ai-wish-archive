"""Unaltered public windows, two re-encodings, and spin-free broken-symmetry controls."""
from source_windows import HERE,np,sources,window,Decoder,JordanWigner,doublet_fit,solve,STATES,BUDGET
from reflection import matrix
from axes import tensor_order,find_axis,exact_bounds,no_axis_lower,eigenspace_blocks,all_angles_bound
from chemistry import canonical_word,integrals_vector
from itertools import combinations
from fractions import Fraction
import gzip
import json


def full_matrix(s):
    from corpus import chem_matrix
    return chem_matrix(dict(n=6,terms=s['terms']))


def rotation(i,j,t):
    x=np.eye(3);c=(1-t*t)/(1+t*t);si=2*t/(1+t*t)
    x[np.ix_([i,j],[i,j])]=[[c,-si],[si,c]]
    return x


def exterior(o):
    # Slater determinants for the full six-spin-orbital Fock space.
    spin=np.kron(o,np.eye(2));basis=[tuple(j for j in range(6) if state&(1<<(5-j))) for state in range(64)]
    u=np.zeros((64,64))
    for particle in range(7):
        ids=[j for j,v in enumerate(basis) if len(v)==particle]
        occ=np.array([basis[j] for j in ids],dtype=int)
        u[np.ix_(ids,ids)]=np.linalg.det(spin[occ[:,None,:,None],occ[None,:,None,:]])
    assert np.max(abs(u.T@u-np.eye(64)))<1e-13
    return u


def gauge(s,o):
    from corpus import decompose
    u=exterior(o);h=full_matrix(s)
    # Keep the scalar separate so it cannot contaminate the small off-diagonal entries.
    identity=s['terms']['IIIIII']
    new=u.T@(h-np.eye(64)*identity)@u
    new=(new+new.T)/2
    ts={};discard=0.
    for k,v in decompose(new).items():
        x,z=k%64,k//64
        if abs(v)<1e-15:
            discard+=abs(v);continue
        ny=(x&z).bit_count()
        assert ny%2==0
        ts[canonical_word(x,z,6)]=(-1)**(ny//2)*v
    ts['IIIIII']=ts.get('IIIIII',0.)+identity
    trial=dict(s,terms=ts)
    err=float(np.linalg.norm(full_matrix(trial)-(new+np.eye(64)*identity),np.inf))
    assert err<1e-11
    return trial,discard,err


def analyze(s,d,reference,original_axes=None,o=None):
    f=doublet_fit(s,d)
    hraw=matrix(s['terms'],True)
    b,_,_,_=solve(s['terms'],f,True,hraw)
    h=tensor_order(hraw); hf=np.array(h,float)
    auto=find_axis(hf)
    rounding=s.get('rounding',0.)
    out=dict(cubic=f[3],oldBound=float(b),oldAccepted=float(b)+rounding<=BUDGET,
             samePlaneAllAngles=float(all_angles_bound(h,*f[:2])),pair=list(f[:2]),**auto)
    if o is not None and original_axes:
        out['transportedAxes']=[float(exact_bounds(h,o.T@axis)[1]) for axis in original_axes]
    if auto['axis'] is not None:
        lo,cap=exact_bounds(h,auto['axis'])
        out.update(lower=float(lo),upper=float(cap),accepted=float(cap)+rounding<=BUDGET)
        if out['accepted']:
            parts=eigenspace_blocks(hf,auto['axis'])
            out['signedError']=float(max(abs(np.sort(np.concatenate(parts))-reference)))
            assert out['signedError']<1.2e-10
    else:
        lo=no_axis_lower(h)
        out.update(globalLower=float(lo),accepted=False)
    return out


def altered(s,jw,seed):
    rng=np.random.default_rng(seed)
    a=rng.standard_normal((3,3));a=(a+a.T)*5e-5
    delta=jw.case(integrals_vector(0.,a,np.zeros((3,3,3,3))))['terms']
    ts=dict(s['terms'])
    for w,c in delta.items(): ts[w]=ts.get(w,0.)+c
    return dict(s,terms=ts)


def run_set(inputs):
    jw=JordanWigner(3);d=Decoder(jw);rows=[]
    for sid,(s,src) in enumerate(inputs):
        ref=np.linalg.eigvalsh(src)
        raw=analyze(s,d,ref)
        h=tensor_order(matrix(s['terms'],True))
        basis=[e for e in np.eye(3) if float(exact_bounds(h,e)[1])+s['rounding']<=BUDGET]
        row=dict(name=s['name'],scale=s['scale'],active=s['active'],chosen=s['chosen'],gap=s['gap'],
                 pointGroup=s['group'],raw=raw,coordinateAxes=[e.tolist() for e in basis])
        i,j=[s['active'].index(k) for k in s['chosen']]
        variants={'pair':rotation(i,j,.217),
                  'mixed':rotation(0,1,.317)@rotation(0,2,-.413)@rotation(1,2,.179)}
        for mode,o in variants.items():
            test,loss,err=gauge(s,o)
            r=analyze(test,d,ref,basis,o)
            r.update(discardedEncodingMass=loss,encodingRowError=err)
            row[mode]=r
        if s['scale']==1.:
            test=altered(s,jw,84017+sid)
            row['broken']=analyze(test,d,np.linalg.eigvalsh(np.array(matrix(test['terms'],True),float)))
        rows.append(row)
    return rows


def tally(rows):
    for name in sorted({r['name'] for r in rows}):
        ss=[r for r in rows if r['name']==name]
        print(name,[(kind,sum(r[kind]['oldAccepted'] for r in ss),sum(r[kind]['accepted'] for r in ss),
                     sum(r[kind].get('globalLower',0)>BUDGET for r in ss)) for kind in ['raw','pair','mixed']],flush=True)


if __name__=='__main__':
    rows=run_set(window(doc) for doc in sources())
    (HERE/'transfer.json').write_text(json.dumps(rows,indent=1)+'\n')
    tally(rows)
