"""Independent representation, physical symmetry and negative-certificate checks."""
from fractions import Fraction
import json
from data import HERE,ROOT,assemble,cases,np
from scipy.linalg import eigh
from lab_audit import subspace_reflection
from proof import SCALE,integers
from exclude import exclusion
from plane_experiment import block_eigenvalues


def rational_checks(primary):
    inputs=list(cases())
    out=[]
    for k in (0,3,4,11):
        case=inputs[k][2]
        fit=primary[k]['raw']['fit'];record=primary[k]['raw']['proof']
        v=integers(np.array(fit['v'])).astype(float)/SCALE
        r=subspace_reflection(v)
        big=np.kron(r,r)
        h=assemble(case,True)
        comm=h@big-big@h
        cap=max(abs(comm).sum(1))/2
        assert float(cap)>=record['upper']*(1-1e-14)
        if 'power' not in record: assert float(cap)==record['upper']
        j=integers(np.array(fit['j']))*Fraction(1,SCALE)
        big=np.kron(j,np.eye(6,dtype=int))+np.kron(np.eye(6,dtype=int),j)
        g=max(abs(h@big-big@h).sum(1))
        assert float(cap+Fraction(11,7)*g)==record['familyUpper']
        out.append(dict(point=inputs[k][1],row=float(cap),generator=float(g)))
    return out


def chain_checks(transfer):
    data={point:case for name,point,case in cases(True) if name=='H6'}
    records=[]
    for path in sorted((ROOT/'raw/recirq/h_6_sto-3g').rglob('*.hdf5')):
        d=path.parent;point=float(d.name.split('_')[-1])
        s,h,g=[np.load(d/(name+'.npy'),allow_pickle=False) for name in ('overlap','h_core','tei')]
        rel=max(np.max(abs(s-s[::-1,::-1])),np.max(abs(h-h[::-1,::-1])),
                np.max(abs(g-g[::-1,::-1,::-1,::-1])))
        _,c=eigh(h,s)
        ref=c.T@s@c[::-1,:]
        v=next(np.asarray(row['rank3']['fit']['v']) for row in transfer if row['name']=='H6' and row['point']==point)
        q=np.linalg.qr(integers(v).astype(float)/SCALE)[0]
        p=q@q.T
        signs,b=np.linalg.eigh((ref+ref.T)/2)
        pa=b[:,signs<0]@b[:,signs<0].T
        dist=min(np.linalg.norm(p-pa,2),np.linalg.norm(np.eye(6)-p-pa,2))
        he=assemble(data[point]);parts=block_eigenvalues(he,q)
        err=max(float(np.max(abs(a-bb))) for a,bb in zip(parts,block_eigenvalues(he,b[:,signs<0])))
        assert len(parts[0])==len(parts[1])==18 and dist<1e-6
        records.append(dict(point=point,distance=float(dist),sourceReversalDiscrepancy=float(rel),blockSpectrumError=err))
    return records


def planted():
    # A diagonal one-body field and a diagonal density-density interaction commute
    # with every coordinate involution. Repeat after a dense orbital basis change.
    from data import remix
    rng=np.random.default_rng(63041)
    a=rng.uniform(size=(6,6));a=(a+a.T)/2
    g=np.zeros((6,6,6,6))
    for i in range(6):
        for j in range(6): g[i,i,j,j]=a[i,j]
    case=dict(e=0.,h=np.diag(rng.normal(size=6)),g=g)
    result=exclusion(remix(case,1523)[0])
    assert all(Fraction(*b)<Fraction(1,10**10) for b in result['lower'].values())
    return result


if __name__=='__main__':
    primary=json.loads((HERE/'primary.json').read_bytes())
    transfer=json.loads((HERE/'transfer.json').read_bytes())
    records=dict(nativeRational=rational_checks(primary),hydrogenChain=chain_checks(transfer),planted=planted())
    (HERE/'checks.json').write_text(json.dumps(records,indent=1)+'\n')
    print('Independent checks:',len(records['nativeRational']),len(records['hydrogenChain']))
