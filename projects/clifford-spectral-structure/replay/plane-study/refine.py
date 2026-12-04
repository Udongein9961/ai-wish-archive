"""Explore the two unresolved cases by fitting all eight Grassmann tangent coordinates."""
import json
from itertools import product
from data import HERE,cases,np,assemble
from scipy.linalg import expm
from planes import centered,initial,coupled_planes,change_basis,sector_indices,spectral_leak
from proof import certify,integer_h


def refine(h,v):
    rank=v.shape[1];basis=np.linalg.qr(v,mode='complete')[0]
    pos,neg=sector_indices(range(rank))
    xs=np.zeros((rank*(6-rank),6,6))
    for x,(i,j) in zip(xs,product(range(rank),range(rank,6))):
        x[i,j]=1;x[j,i]=-1
    lifted=np.array([np.kron(x,np.eye(6))+np.kron(np.eye(6),x) for x in xs])
    for _ in range(24):
        ht=change_basis(h,basis)
        f=ht[np.ix_(pos,neg)].ravel()
        jac=(ht@lifted-lifted@ht)[:,pos][:,:,neg].reshape(len(xs),-1).T
        direction=np.linalg.lstsq(jac,-f,rcond=1e-10)[0]
        size=np.linalg.norm(direction)
        if size<5e-15: break
        step=np.einsum('a,aij->ij',direction,xs)/max(1.,size/.35)
        previous=np.linalg.norm(f)
        for scale in (1.,.5,.125,.03125):
            x=basis@expm(scale*step)
            if np.linalg.norm(change_basis(h,x)[np.ix_(pos,neg)])<previous: break
        else: break
        basis=x
    return basis[:,:rank]


if __name__=='__main__':
    rows=[]
    for name,p,z in [*cases(),*cases(True)]:
        if (name,p) not in [('FeS',1.826),('N2',1.2)]: continue
        h=centered(assemble(z))
        seeds=[v for _,_,v in initial(h)]
        family=coupled_planes(h)
        if family is not None: seeds.append(family['v'])
        outputs=[refine(h,v) for v in seeds]
        v=min(outputs,key=lambda v:spectral_leak(h,v))
        fit=dict(v=v,j=None)
        rec=certify(integer_h(z),fit)
        rows.append(dict(name=name,point=p,starts=len(seeds),v=v.tolist(),proof=rec))
        print(name,p,rec['lower'],rec['upper'],rec['accepted'])
    (HERE/'refinement.json').write_text(json.dumps(rows,indent=1)+'\n')
