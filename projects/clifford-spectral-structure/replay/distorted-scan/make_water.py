"""Recompute a fixed active-space electronic Hamiltonian on published XYZ coordinates."""
from common import HERE
from chemistry import integrals_vector,Determinants
from time import perf_counter
import gzip
import hashlib
import json
import numpy as np
from pyqint import HF,Molecule


def sample(mol,xyz):
    for name,coord in zip(('O','H','H'),xyz):
        mol.add_atom(name,*coord,unit='angstrom')
    solver=HF(mol,'sto3g')
    rhf=solver.rhf(tolerance=1e-12,itermax=150)
    assert len(rhf['energies'])<150
    initial_energy=float(rhf['energy'])
    iterations=len(rhf['energies'])
    for _ in range(12):
        # Energy-only SCF termination can retain a stale Fock matrix. Warm restart
        # until recomputing the Fock matrix from the final density is consistent.
        rhf=solver.rhf(tolerance=1e-12,itermax=150,orbc_init=rhf['orbc'],use_diis=False)
        iterations+=len(rhf['energies'])
        p,eri=rhf['density'],rhf['tetensor']
        f=rhf['hcore']+np.einsum('kl,ijlk->ij',p,eri)-0.5*np.einsum('kl,iklj->ij',p,eri)
        residual=np.max(abs(f@p@rhf['overlap']-rhf['overlap']@p@f))
        energy_check=0.5*np.sum(p*(rhf['hcore']+f))+rhf['enucrep']
        if residual<1e-11 and abs(energy_check-rhf['energy'])<1e-11: break
    else: raise ArithmeticError('SCF density did not meet consistency tolerance')
    c=rhf['orbc']
    assert np.max(abs(c.T@rhf['overlap']@c-np.eye(7)))<1e-10
    h=c.T@rhf['hcore']@c
    g=np.einsum('uvwx,up,vq,wr,xs->pqrs',rhf['tetensor'],c,c,c,c,optimize=True)
    # Restore the real integral permutation identities at roundoff level.
    g=(g+g.swapaxes(0,1))/2
    g=(g+g.swapaxes(2,3))/2
    g=(g+g.transpose(2,3,0,1))/2
    h=(h+h.T)/2
    const=rhf['enucrep']+2*np.trace(h[:3,:3])
    for i in range(3):
        for j in range(3):
            const+=2*g[i,i,j,j]-g[i,j,j,i]
    effective=h[3:,3:].copy()
    for i in range(3):
        effective+=2*g[3:,3:,i,i]-g[3:,i,i,3:]
    return integrals_vector(const,effective,g[3:,3:,3:,3:]),float(rhf['energy']),iterations,float(residual),initial_energy


def main():
    raw=(HERE/'water_monomer.xyz').read_bytes()
    assert hashlib.md5(raw).hexdigest()=='efa6e057541497f86eeffa603cdaa539'
    lines=raw.decode().splitlines()
    assert len(lines)==5000
    records=[]
    timings=[]
    det=Determinants(4)
    for i in [*range(16),*range(16,1000,16)]:
        atoms=[line.split() for line in lines[5*i+2:5*i+5]]
        assert [row[0] for row in atoms]==['O','H','H']
        xyz=np.array([row[1:] for row in atoms],float)
        t=perf_counter()
        v,energy,niter,res,initial=sample(Molecule('Water'),xyz)
        seconds=perf_counter()-t
        timings.append(seconds)
        err=abs(det.matrix(v)[240,240]-energy)
        assert err<2e-11,(i,err)
        bonds=xyz[1:]-xyz[0]
        lengths=np.linalg.norm(bonds,axis=1)
        angle=np.degrees(np.arccos(bonds[0]@bonds[1]/lengths.prod()))
        records.append(dict(id=i+1,xyz=xyz.tolist(),bond=lengths.tolist(),angle=float(angle),
                            integrals=v.tolist(),rhf=energy,hfError=err,iterations=niter,
                            initialRHF=initial,densityResidual=res))
        if len(records)%10==0: print(len(records),round(seconds,3),flush=True)
    (HERE/'water.json.gz').write_bytes(gzip.compress(json.dumps(records,separators=(',',':')).encode(),mtime=0))
    (HERE/'generation-seconds.json').write_text(json.dumps(timings)+'\n')
    print('archived',len(records),max(s['hfError'] for s in records),flush=True)


if __name__=='__main__':
    main()
