"""Independent spectra, rounded-matrix cut bounds, and signed-permutation diagnostics."""
import json
from common import NativeSector,cistring,np,points,HERE
from engine import Engine
from scipy.optimize import linear_sum_assignment


def symmetric(mat):
    return np.tril(mat)+np.tril(mat,-1).T


def row_cap(mat,parts):
    if len(parts)<2:
        return 0.
    labels=np.zeros(len(mat),int)
    for k,ix in enumerate(parts):
        labels[ix]=k
    value=np.sum(abs(mat),axis=1,where=labels[:,None]!=labels).max()
    # Positive row sums, binary64. Allow more than n rounding operations per row.
    return float(np.nextafter(value*(1+4*len(mat)*np.finfo(float).eps),np.inf))


def wedge(q,k):
    strings=cistring.make_strings(range(len(q)),k)
    occ=np.array([[j for j in range(len(q)) if int(s)>>j&1] for s in strings])
    return np.linalg.det(q[occ[:,None,:,None],occ[None,:,None,:]])


def lab_motion(p,previous):
    if not len(p['projectors']):
        return {},None
    proj=p['projectors'];h,g=p['h'],p['g'];m=len(h)
    ops=np.array([sum((-1)**((j&s).bit_count())*x for j,x in enumerate(proj)) for s in range(1,8)])
    diag=np.sort(ops.diagonal(axis1=1,axis2=2))
    dist=[];leak=[]
    for op in ops:
        i,j=linear_sum_assignment(-abs(op))
        perm=np.zeros_like(op);perm[i,j]=np.where(op[i,j]>=0,1.,-1.)
        dist.append(float(np.linalg.norm(op-perm)))
        both=np.kron(op,op)
        leak.append(float(max(np.max(abs(h@op-op@h)),
                              np.max(abs(g.reshape(m*m,m*m)@both-both@g.reshape(m*m,m*m))))))
    motion=None if previous is None else float(np.linalg.norm(diag-previous,axis=1).max())
    return dict(nonmonomial=max(dist),signedPermutationLower=motion,
                metricDefect=max(float(np.linalg.norm(op@op-np.eye(m))) for op in ops),labCommutators=leak),diag


def verify(seq):
    p=seq[0];m=len(p['h']);a,b=p['a'],p['b']
    names=['frozen','one','align','sector','reuse','refined']
    if len(p['projectors']):
        names+=['lab']
    if 'canonicalMap' in p:
        names+=['known','upstream']
    engines={name:Engine(m,a,b,name) for name in names}
    native=NativeSector(m,a,b)
    rows=[];prev=None
    for p in seq:
        raw=symmetric(native.matrix(p['h'],p['g']))
        local,prev=lab_motion(p,prev)
        ref=p['ref']
        r=dict(r=p['r'],labMotion=local,sourceFrameError=p.get('frameError'),publicSpectrumGap=p.get('fileSpectrumGap'),
               publisherGroundGap=abs(ref[0]-p['authorEnergy']) if 'authorEnergy' in p else None,
               gradient=p.get('boysGradient'),aoMetric=p.get('aoMetricError'),routes={})
        if 'spreads' in p:
            r['spreadImprovement']=(p['spreads'][:,0]-p['spreads'].min(axis=1)).tolist()
        for name,engine in engines.items():
            h,g,q,parts,bound=engine.plan(p)
            mat=symmetric(native.matrix(h,g))
            bins=parts or [np.arange(len(mat))]
            spec=np.sort(np.concatenate([np.linalg.eigvalsh(mat[np.ix_(ix,ix)]) for ix in bins]))+p['e']
            cap=row_cap(mat,parts)
            err=float(max(abs(spec-ref)))
            assert cap<=1e-9 and err<1e-9,(p['r'],name,cap,err)
            rec=dict(sizes=sorted(map(len,bins),reverse=True),rowUpper=cap,spectrumError=err,estimatedCut=bound)
            if name=='refined':
                # Independent determinant-basis lift of the inferred one-particle rotation.
                u=np.kron(wedge(q,a),wedge(q,b))
                residual=float(np.linalg.norm(u.T@(raw@u)-mat,np.inf))
                assert residual<1e-9,(p['r'],residual)
                rec['exteriorRowResidual']=residual
                rec['orthogonality']=float(np.linalg.norm(q.T@q-np.eye(m),np.inf))
            r['routes'][name]=rec
        rows.append(r)
    return rows


if __name__=='__main__':
    result={name:verify(seq) for name,seq in points().items()}
    (HERE/'verified.json').write_text(json.dumps(result,indent=1,allow_nan=False)+'\n')
