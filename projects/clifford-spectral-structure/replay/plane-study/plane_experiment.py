"""Save blind predictions before comparing them with molecular-frame labels."""
import json
from data import HERE,assemble,cases,freeze_check,load,np,remix
from planes import BUDGET,IDENTITY,centered,initial,propose
from proof import certify,integer_h,integers,SCALE


def pack(fit):
    return {k:(v.tolist() if isinstance(v,np.ndarray) else v) for k,v in fit.items()}


def block_eigenvalues(h,v):
    q=np.linalg.qr(v,mode='complete')[0]
    lifted=np.kron(q,q)
    rank=v.shape[1]
    neg=np.arange(6)<rank
    signs=(neg[:,None]^neg).ravel()
    matrix=lifted.T@h@lifted
    return [np.linalg.eigvalsh(matrix[np.ix_(signs==s,signs==s)]) for s in (False,True)]


def run(case,rank=2,baseline=False):
    h=assemble(case)
    ex=integer_h(case)
    fit=propose(h,rank)
    proof=certify(ex,fit)
    record=dict(fit=pack(fit),proof=proof)
    if proof['accepted']:
        parts=block_eigenvalues(h,integers(fit['v']).astype(float)/SCALE)
        record['fullSpectrumError']=float(max(abs(np.sort(np.concatenate(parts))-np.linalg.eigvalsh(h))))
        assert record['fullSpectrumError']<1.01e-10
    if baseline:
        _,name,v=initial(centered(h))[0]
        record['initial']=dict(source=name,v=v.tolist(),proof=certify(ex,dict(v=v,j=None)))
    return record


def predict():
    freeze_check()
    primary=[];other=[]
    for k,(name,point,z) in enumerate(cases()):
        mixed,_=remix(z,81397+k)
        perturb=np.random.default_rng(97731+k).normal(size=(6,6))
        disturbed=dict(z,h=z['h']+5e-5*(perturb+perturb.T))
        primary.append(dict(point=point,raw=run(z,baseline=True),mixed=run(mixed,baseline=True),
                            disturbed=run(disturbed)))
    (HERE/'primary.json').write_text(json.dumps(primary,indent=1)+'\n')
    for name,point,z in cases(True):
        row=dict(name=name,point=point,rank2=run(z))
        if not row['rank2']['proof']['accepted']: row['rank3']=run(z,3)
        other.append(row)
    assert len(primary)==12 and len(other)==22
    (HERE/'transfer.json').write_text(json.dumps(other,indent=1)+'\n')


def score():
    from coupled import laboratory
    from scipy.linalg import expm
    predictions=json.loads((HERE/'primary.json').read_bytes())
    out=[]
    for k,(row,z) in enumerate(zip(predictions,load(),strict=True)):
        assert z['point']==row['point']
        h=assemble(z)
        _,_,_,_,vec,sgn=laboratory(z,h,False)
        reference=vec[:,sgn<0]
        rr=block_eigenvalues(h,reference)
        mixed,q=remix(z,81397+k)
        for mode,gauge,hm in [('raw',IDENTITY,h),('mixed',q,assemble(mixed))]:
            pred=row[mode]
            p=gauge.T@reference@reference.T@gauge
            fit=pred['fit']
            def distance(v):
                q=np.linalg.qr(v)[0]
                return float(np.linalg.norm(p-q@q.T,2))
            v=integers(np.asarray(fit['v'])).astype(float)/SCALE
            result=dict(point=z['point'],mode=mode,initialDistance=distance(row[mode]['initial']['v']),
                        distance=distance(v))
            for tag,columns in [('initial',np.array(row[mode]['initial']['v'])),('representative',v)]:
                result[tag+'BlockError']=max(float(np.max(abs(a-b))) for a,b in
                                             zip(rr,block_eigenvalues(hm,columns)))
            if fit['j'] is not None:
                j=integers(np.array(fit['j'])).astype(float)/SCALE
                u=np.column_stack([v[:,0],j@v[:,0]])
                co,si=np.linalg.eigh(u.T@p@u)[1][:,-1]
                phi=(np.arctan2(si,co)+np.pi/2)%np.pi-np.pi/2
                aligned=expm(j*phi)@v
                endpoint=expm(j*np.pi/2)@v
                qr=np.linalg.qr(v)[0];qe=np.linalg.qr(endpoint)[0]
                result.update(alignedDistance=distance(aligned),angle=phi,
                              separation=float(np.linalg.norm(qr@qr.T-qe@qe.T,2)),
                              blockSpectrumError=max(float(np.max(abs(a-b))) for a,b in zip(rr,block_eigenvalues(hm,aligned))))
            out.append(result)
    (HERE/'reference.json').write_text(json.dumps(out,indent=1)+'\n')


if __name__=='__main__':
    predict()
    score()
