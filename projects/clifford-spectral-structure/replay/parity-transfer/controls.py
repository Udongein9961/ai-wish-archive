"""Recovery when a transient term destroys only part of a molecule's parity group."""
import json
from itertools import combinations
from data import HERE,NativeSector,ParityReuse,canonical,groups,load,native_states,np,values
from routes import SupportLookup


def run(p):
    a,b,_=native_states(p)
    base,_=groups(p.h,p.g,a,b)
    for i,j in combinations(range(p.m),2):
        h=p.h.copy()
        h[i,j]+=3e-7
        h[j,i]+=3e-7
        smaller,_=groups(h,p.g,a,b)
        if 1<len(smaller)<len(base):
            break
    else:
        raise AssertionError('No intermediate subgroup in control')
    frozen=ParityReuse(a,b);lookup=SupportLookup(p.m,a,b)
    native=NativeSector(p.m,p.a,p.b)
    result=[]
    for kind,one in [('original',p.h),('perturbed',h),('restored',p.h)]:
        mat=native.matrix(one,p.g)
        target=np.linalg.eigvalsh(mat)
        old=frozen.step(one,p.g);new=lookup.step(one,p.g)
        fresh,_=groups(one,p.g,a,b)
        assert np.array_equal(canonical(new,len(mat)),canonical(fresh,len(mat)))
        error=max(np.max(abs(values(mat,ix)-target)) for ix in (new,old))
        assert error<1e-9
        result.append(dict(input=kind,frozen=len(old),maximal=len(new),maxError=float(error)))
    assert result[-1]['frozen']<result[-1]['maximal']
    return dict(name=p.name,r=p.r,changed=[i,j],delta=3e-7,observations=result)


if __name__=='__main__':
    scans=load()
    (HERE/'controls.json').write_text(json.dumps(run(scans['H2O'][0]),indent=1)+'\n')
