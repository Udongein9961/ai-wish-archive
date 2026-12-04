"""Apply the locked rule at the eleven other published geometries in the same N2 scan."""
import json
from hashlib import sha256
from model import HERE,inputs,np
from coverage import Certified
from operators import ROT
from common import full,points
from pyscf import gto


def quadrupole(p,catalog,*,axis=None):
    path=ROT.parent/'orbital-scan/raw/bqc'/p['archive']/'inputs/source_integrals.npz'
    digest=sha256(path.read_bytes()).hexdigest()
    assert digest==catalog[p['archive']]
    with np.load(path,allow_pickle=False) as z:
        mol=gto.M(atom=list(zip(z['symbols'].tolist(),z['geometry_angstrom'])),unit='Angstrom',
                  basis=json.loads(z['basis_definition_json'].item()),verbose=0)
        c=z['selected_mp2_natural_coeff']
        metric=mol.intor_symmetric('int1e_ovlp')
        assert list(z['ao_labels'])==mol.ao_labels() and abs(metric-z['ao_overlap']).max()<1e-10
        assert abs(c.T@metric@c-np.eye(len(p['h']))).max()<1e-8
        assert not np.any(z['geometry_angstrom'].mean(axis=0))
        with mol.with_common_orig((0.,0.,0.)):
            rr=mol.intor('int1e_rr',comp=9)
        if axis is None:
            field=2*rr[8]-rr[0]-rr[4]
        else:
            axis=np.asarray(axis,dtype=float)
            if axis.shape!=(3,) or not np.isclose(axis@axis,1.,rtol=0.,atol=1e-14):
                raise ValueError('quadrupole axis must be a unit vector')
            field=3*np.tensordot(np.outer(axis,axis).ravel(),rr,axes=(0,0))-(rr[0]+rr[4]+rr[8])
        op=c.T@field@c
    return (op+op.T)*.5,digest


def main():
    catalog={r['id']:r['integral_sha256'] for r in json.loads((ROT.parent/'two-hole-study/catalog.json').read_bytes())['datasets']}
    rows=[]
    for p in points()['N2']:
        v,digest=quadrupole(p,catalog)
        if p['r']==1.2:
            assert np.array_equal(v,inputs()[1])
            continue
        bank=Certified(p,v)
        errors=[]
        for t in np.linspace(-bank.width,bank.width,33):
            ref=full(p['h']+t*v,p['g'],0.,p['a'],p['b'])
            errors.append(float(max(abs(bank.model.values(t)-ref))))
            assert max(abs(bank.values(t)-ref))<1e-9
        rows.append(dict(r=p['r'],source=digest,accepted=bank.accepted,bound=bank.bound,
                         routes=[x['route'] for x in bank.sectors],calls=sum(x['calls'] for x in bank.sectors),
                         sampledMax=max(errors)))
        print(p['r'],bank.accepted,bank.bound,max(errors),flush=True)
    assert len(rows)==11
    (HERE/'transfer.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
