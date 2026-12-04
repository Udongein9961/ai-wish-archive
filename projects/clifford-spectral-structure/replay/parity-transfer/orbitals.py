"""Independent point-group RHF calculation and orbital ordering audit at source geometries."""
import json
from dataclasses import replace
from functools import lru_cache
from itertools import combinations
from data import HERE,load,np
from pyscf import gto,scf,symm
from scipy.optimize import brentq,linear_sum_assignment


def molecule(p):
    xyz=p.geometry
    if p.name=='LiH':
        length=np.linalg.norm(xyz[0]-xyz[1])
        atoms=[('Li',(0,0,0)),('H',(0,0,length))]
    else:
        central=np.argmin(np.sum((xyz[:,None]-xyz)**2,axis=(1,2)))
        bonds=np.delete(xyz-xyz[central],central,axis=0)
        lengths=np.linalg.norm(bonds,axis=1)
        assert abs(lengths[0]-lengths[1])<1e-6
        length=lengths.mean()
        cosine=np.clip(bonds[0]@bonds[1]/length**2,-1.,1.)
        half=np.arccos(cosine)/2
        if p.name=='BeH2':
            assert cosine<-.999999
            atoms=[('Be',(0,0,0)),('H',(0,0,length)),('H',(0,0,-length))]
        else:
            atoms=[('O',(0,0,0)),('H',(length*np.sin(half),0,length*np.cos(half))),
                   ('H',(-length*np.sin(half),0,length*np.cos(half)))]
    assert abs(length*0.529177210903-p.r)<.001
    return gto.M(atom=atoms,unit='Bohr',basis='sto-3g',charge=0,spin=0,verbose=0,
                 symmetry='D2h' if p.name=='BeH2' else 'C2v')


def branches(labels):
    seen={};keys=[]
    for ir in labels:
        seen[ir]=1+seen.get(ir,0)
        keys.append(f'{ir}.{seen[ir]}')
    return keys


def canonical_rhf(p):
    mol=molecule(p)
    mf=scf.RHF(mol)
    mf.conv_tol=1e-12
    mf.kernel()
    assert mf.converged
    order=np.argsort(mf.mo_energy,kind='stable')
    c=mf.mo_coeff[:,order]
    labels=list(map(str,symm.label_orb_symm(mol,mol.irrep_name,mol.symm_orb,c)))
    return mol,c,mf.mo_energy[order],labels


def run(seq):
    rows=[];prior=None
    for p in seq:
        mol,c,eps,labels=canonical_rhf(p)
        keys=branches(labels)
        occupied=np.flatnonzero(p.hf[::2])
        f=p.h+sum(2*p.g[:,:,k,k]-p.g[:,k,k,:] for k in occupied)
        ei=np.diag(f)
        row=dict(r=p.r,labels=labels,energy=eps.tolist(),sourceFockDiagonal=ei.tolist(),
                 sourceOffdiag=float(np.max(abs(f-np.diag(ei)))),
                 fockEnergyDiff=float(max(abs(np.sort(ei)-eps))),
                 indexEnergyDiff=float(max(abs(ei-eps))),orderChanges=[])
        if prior:
            old,previous,old_keys,old_eps=prior
            overlap=previous.T@gto.intor_cross('int1e_ovlp',old,mol)@c
            forward=linear_sum_assignment(-abs(overlap)**2)[1]
            row['overlapAssignment']=forward.tolist()
            for i,j in combinations(range(len(eps)),2):
                u,v=keys.index(old_keys[i]),keys.index(old_keys[j])
                if u>v and min(old_eps[j]-old_eps[i],eps[u]-eps[v])>1e-5:
                    row['orderChanges'].append(dict(branches=[old_keys[i],old_keys[j]],
                        gapBefore=float(old_eps[j]-old_eps[i]),gapAfter=float(eps[u]-eps[v]),
                        overlaps=[float(abs(overlap[i,u])),float(abs(overlap[j,v]))]))
            if row['orderChanges']:
                prev=seq[len(rows)-1]
                @lru_cache(maxsize=None)
                def energies(r):
                    t=(r-prev.r)/(p.r-prev.r)
                    temp=replace(p,r=r,geometry=(1-t)*prev.geometry+t*p.geometry)
                    _,_,e,lbl=canonical_rhf(temp)
                    return dict(zip(branches(lbl),e,strict=True))
                for pair in row['orderChanges']:
                    x,y=pair['branches']
                    def gap(r):
                        d=energies(r)
                        return d[x]-d[y]
                    root=brentq(gap,prev.r,p.r,xtol=1e-8)
                    observed=float(abs(gap(root)))
                    pair.update(rhfRoot=float(root),residual=observed,nearCrossing=observed<1e-7)
        rows.append(row)
        prior=mol,c,keys,eps
    return rows


if __name__=='__main__':
    result={name:run(seq) for name,seq in load().items()}
    (HERE/'orbitals.json').write_text(json.dumps(result,indent=1)+'\n')
