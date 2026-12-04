"""Apply the frozen zero-field rule to all two preselected external test groups."""
from hashlib import sha256
import json
from math import comb
from certificate import BUDGET,cap,norms,witness
from operators import HERE,ROT,blocks,matrix,np,propose
from common import full


def inputs():
    root = ROT.parent
    catalog = (root/'two-hole-study/catalog.json').read_bytes()
    assert sha256(catalog).hexdigest()=='d8f019604fdbbe3b3bc8ca8db856105568b2591579c73b5697f88877472b0d4f'
    for row in json.loads(catalog)['datasets']:
        name = row['id']
        m,n,s = [row[k] for k in ('active_spatial_orbitals','active_electrons','spin_2S')]
        a,b = (n+s)//2,(n-s)//2
        dim = comb(m,a)*comb(m,b)
        if name.startswith('fes_anorccmb_cas6e6o_') and s==4:
            path = root/'orbital-scan/raw/bqc'/name/'inputs/source_integrals.npz'
            family = 'FeS'
        elif name.startswith('molvqe21_') and s>0 and m-a==2 and dim<=448:
            path = root/'two-hole-study/inputs'/(name+'.npz')
            family = 'MolVQE-21'
        else:
            continue
        assert sha256(path.read_bytes()).hexdigest()==row['integral_sha256']
        with np.load(path,allow_pickle=False) as z:
            yield name,dict(a=a,b=b,h=z['one_body_integrals'],g=z['two_body_integrals'],e=z['core_constant'].item(),family=family)


def check(p):
    h,g,_,ix,mask = propose(p,'raw')
    a,c,b = blocks(matrix(p,h,g),ix)
    direct = norms(b)[0]
    if direct<=BUDGET:
        energies = np.sort(np.r_[np.linalg.eigvalsh(a),np.linalg.eigvalsh(c)])
        bound,mode = direct,'first'
    else:
        x,energies,_ = witness(a,c,b)
        bound = cap(a,c,b,x)
        mode = 'gap' if bound<=BUDGET else 'whole'
    reference = full(h,g,p['e'],p['a'],p['b'])
    error = float(max(abs(energies+p['e']-reference)))
    if mode!='whole':
        assert error<BUDGET
    return dict(mask=mask,dim=len(reference),family=p['family'],route=mode,
                direct=direct,bound=bound,discardError=error)


if __name__=='__main__':
    results = {name:check(p) for name,p in inputs()}
    assert len(results)==21
    (HERE/'transfer.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    for name,r in results.items():
        print(name,r['route'],r['bound'],r['discardError'])
