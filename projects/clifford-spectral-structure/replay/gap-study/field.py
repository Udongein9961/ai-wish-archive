"""Frozen-orbital N2 Hamiltonian in an axial quadrupole potential, in atomic units."""
import json
from hashlib import sha256
from operators import HERE,ROT,case,np
from pyscf import gto


def generate():
    p = case('N2')
    path = ROT.parent/'orbital-scan/raw/bqc'/p['archive']/'inputs/source_integrals.npz'
    digest = sha256(path.read_bytes()).hexdigest()
    catalog = json.loads((ROT.parent/'two-hole-study/catalog.json').read_bytes())
    assert digest == next(r['integral_sha256'] for r in catalog['datasets'] if r['id']==p['archive'])
    with np.load(path,allow_pickle=False) as z:
        mol = gto.M(atom=list(zip(z['symbols'].tolist(),z['geometry_angstrom'])),unit='Angstrom',
                    basis=json.loads(z['basis_definition_json'].item()),verbose=0)
        metric = mol.intor_symmetric('int1e_ovlp')
        assert mol.ao_labels() == list(z['ao_labels'])
        assert abs(metric-z['ao_overlap']).max()<1e-10
        origin = z['geometry_angstrom'].mean(axis=0)
        assert max(abs(origin))==0
        with mol.with_common_orig(origin):
            rr = mol.intor('int1e_rr',comp=9)
        op = 2*rr[8]-rr[0]-rr[4]
        c = z['selected_mp2_natural_coeff']
        core = z['full_mo_coeff'][:,:int(z['ncore'])]
        orth = float(abs(c.T@metric@core).max())
        assert orth<1e-8 and abs(c.T@metric@c-np.eye(len(p['h']))).max()<1e-8
        active = c.T@op@c
        r = mol.atom_coords()
        nuclear = float(mol.atom_charges()@(2*r[:,2]**2-r[:,0]**2-r[:,1]**2))
        offset = 2*np.trace(core.T@op@core)-nuclear
    return (active+active.T)*.5,float(offset),digest,orth


if __name__=='__main__':
    v,e,d,orth = generate()
    np.savez(HERE/'quadrupole.npz',v=v,e=e,source=d,coreOverlap=orth)
    print('source',d,'scalar slope',e,'core overlap',orth)
