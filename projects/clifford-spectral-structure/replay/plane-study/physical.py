"""Test the recovered planes on all 400 signed eigenvalues of the six-electron sector."""
from fractions import Fraction
from itertools import product
from pathlib import Path
from statistics import median
from time import perf_counter_ns
import json
import random
import sys
from data import HERE,ROOT,assemble,cases,freeze_check,load,np
from planes import PAIRS,centered,generator_residual,propose
from proof import SCALE,TOL,integers,plane_fraction
from coupled import laboratory
from chemistry import integrals_vector,pairs
from scipy.sparse import csr_matrix,kron
sys.path.insert(0,str(ROOT))
from validate import SpinSector
from spin import spin_states
from refine import refine


def coefficient_maps():
    pair=pairs(6);num={p:i for i,p in enumerate(pair)}
    fields={p:i+22 for i,p in enumerate(pairs(21))}
    one=np.array([[num[tuple(sorted((i,j),reverse=True))]+1 for j in range(6)] for i in range(6)])
    two=np.array([fields[tuple(sorted((one[i,j]-1,one[k,l]-1),reverse=True))]
                  for i,j,k,l in product(range(6),repeat=4)]).reshape((6,)*4)
    return one,two


ONE,TWO=coefficient_maps()


def components(case):
    values=integrals_vector(case['e'],case['h'],case['g'])
    return values,values[ONE],values[TWO]


def bound(case,fit):
    vec,_,_=components(case)
    coeff=[float(v).as_integer_ratio() for v in vec]
    den=max(d for _,d in coeff)
    exact=np.array([n*(den//d) for n,d in coeff],dtype=object)
    one=exact[ONE];two=exact[TWO].transpose(0,2,1,3).reshape(36,36)
    r,rd=plane_fraction(fit['v'])
    def comm(a,b,d):
        return Fraction(max(abs(a@b-b@a).sum(1)),d*den)
    cap=3*comm(one,r,rd)+Fraction(15,2)*comm(two,np.kron(r,r),rd**2)
    out=dict(upper=float(cap),accepted=cap<=TOL)
    if fit['j'] is not None:
        j=integers(fit['j']);eye=np.eye(6,dtype=int)
        rate=6*comm(one,j,SCALE)+15*comm(two,np.kron(j,eye)+np.kron(eye,j),SCALE)
        family=cap+Fraction(11,7)*rate
        out.update(familyUpper=float(family),familyAccepted=family<=TOL)
    return out


def spin_vectors(states):
    patterns={}
    for i,s in enumerate(states):
        key=tuple(((int(s)>>(2*k))&3).bit_count() for k in range(6))
        patterns.setdefault(key,[]).append(i)
    columns=[[] for _ in range(4)]
    # Compute S_- S_+ within each spatial occupancy pattern, preserving sparse CSFs.
    for positions in patterns.values():
        targets={}
        for col,pos in enumerate(positions):
            s=int(states[pos])
            for k in range(6):
                bit=1<<(2*k)
                if s&(3*bit)==bit: targets.setdefault(s^(3*bit),[]).append(col)
        gram=np.zeros((len(positions),len(positions)))
        for js in targets.values(): gram[np.ix_(js,js)]+=1
        w,b=np.linalg.eigh(gram)
        for val,v in zip(w,b.T):
            spin=round((np.sqrt(max(0.,1+4*val))-1)/2)
            assert abs(val-spin*(spin+1))<1e-10
            x=np.zeros(400);x[positions]=v;columns[spin].append(x)
    assert [len(group) for group in columns]==[175,189,35,1]
    return [np.array(group) for group in columns]


def orbital_axes(case,metadata,mode):
    if mode.startswith('lab'):
        _,_,_,_,basis,sign=laboratory(metadata,assemble(case),False)
        return dict(v=basis[:,sign<0],j=None)
    return propose(assemble(case))


def rotate(case,v):
    basis=np.linalg.qr(integers(v).astype(float)/SCALE,mode='complete')[0]
    _,h,g=components(case)
    new=np.einsum('abcd,ai,bj,ck,dl->ijkl',g,basis,basis,basis,basis,optimize=True)
    return integrals_vector(case['e'],basis.T@h@basis,new)


def improve_family(case,fit):
    h=centered(assemble(case))
    rotations=np.zeros((15,6,6))
    for x,(i,j) in zip(rotations,PAIRS,strict=True): x[i,j]=1;x[j,i]=-1
    design=np.array([generator_residual(h,x).ravel() for x in rotations]).T
    _,singular,vh=np.linalg.svd(design,full_matrices=False)
    j=np.einsum('k,kij->ij',vh[-1],rotations)
    j*=np.sign(np.vdot(j,fit['j']))*np.linalg.norm(fit['j'])/np.linalg.norm(j)
    return dict(v=refine(h,fit['v']),j=j)


class Solver:
    def __init__(self,mode):
        self.mode=mode
        self.native=SpinSector(6,3,3).map
        states=spin_states(6,3,3)
        parity=np.array([(int(s)&(15<<8)).bit_count()%2 for s in states])
        self.blocks=[];self.sizes=[]
        if mode=='dense': return
        spin=mode=='spin' or mode.endswith('Spin')
        bases=spin_vectors(states) if spin else [np.eye(400)]
        for u in bases:
            groups=[u] if mode=='spin' else [u[parity[np.argmax(abs(u),axis=1)]==k] for k in (0,1)]
            for block in groups:
                if not len(block): continue
                b=csr_matrix(block)
                self.blocks.append((kron(b,b,format='csr')@self.native).tocsr())
                self.sizes.append(len(block))

    def step(self,case,metadata):
        vec=integrals_vector(case['e'],case['h'],case['g'])
        info={}
        if self.mode not in ('dense','spin'):
            fit=orbital_axes(case,metadata,self.mode)
            info=bound(case,fit)
            if self.mode=='autoFamily' and fit['j'] is not None and not info['familyAccepted']:
                fit=improve_family(case,fit);info=bound(case,fit)
            if info['accepted']: vec=rotate(case,fit['v'])
        if self.mode=='dense' or info.get('accepted') is False:
            return np.linalg.eigvalsh((self.native@vec).reshape(400,400)),info
        return np.sort(np.concatenate([np.linalg.eigvalsh((m@vec).reshape(n,n))
                                       for m,n in zip(self.blocks,self.sizes)])),info


def main():
    freeze_check()
    frames=list(cases())[4:];metadata=list(load())[4:]
    modes=['dense','spin','lab','auto','labSpin','autoSpin','autoFamily']
    dense=Solver('dense')
    refs=[dense.step(z,None)[0] for _,_,z in frames]
    # Audit the actual 208+192 blocks and the publisher's reference energy independently.
    states=spin_states(6,3,3)
    odd=np.array([(int(s)&(15<<8)).bit_count()%2==1 for s in states]);assert sum(odd)==192
    audit=[]
    for (_,point,z),label,ref in zip(frames,metadata,refs,strict=True):
        fit=propose(assemble(z));vec=rotate(z,fit['v'])
        h=(dense.native@vec).reshape(400,400)
        measured=float(np.linalg.norm(h[np.ix_(odd,~odd)],2))
        cert=bound(z,fit)
        assert measured<cert['upper']+1e-13
        spec=lambda h:[np.linalg.eigvalsh(h[np.ix_(cut,cut)]) for cut in (odd,~odd)]
        original=spec(h)
        other=orbital_axes(z,label,'lab')
        domain=spec((dense.native@rotate(z,other['v'])).reshape(400,400))
        error=max(float(max(abs(a-b))) for a,b in zip(original,domain))
        path=next((ROOT/'raw/bqc').glob('n2_cc*'+'_r'+f'{point:.4f}'.replace('.','p')+'/metadata.json'))
        public=json.loads(path.read_bytes())['reference_energy_hartree']
        eref=float(min(abs(ref-public)));assert eref<1e-9
        row=dict(point=point,measured=measured,domainBlockError=error,publishedEnergyError=eref,**cert)
        if not cert['familyAccepted']:
            improved=improve_family(z,fit)
            new=spec((dense.native@rotate(z,improved['v'])).reshape(400,400))
            row['refined']=dict(v=improved['v'].tolist(),j=improved['j'].tolist(),
                                domainBlockError=max(float(max(abs(a-b))) for a,b in zip(new,domain)),
                                **bound(z,improved))
        audit.append(row)
    rng=random.Random(18821)
    costs={key:{mode:[] for mode in modes} for key in ('cold','ready')}
    for _ in range(5):
        rng.shuffle(modes)
        for mode in modes:
            start=perf_counter_ns();solver=Solver(mode);setup=(perf_counter_ns()-start)/1e6
            ts=[]
            for (_,_,z),m,ref in zip(frames,metadata,refs,strict=True):
                start=perf_counter_ns();val,info=solver.step(z,m)
                ts.append((perf_counter_ns()-start)/1e6)
                assert max(abs(val-ref))<1.01e-10
            costs['ready'][mode].append(ts)
            costs['cold'][mode].append([ts[0]+setup,*ts[1:]])
    record=dict(audit=audit,times=costs)
    (HERE/'physical.json').write_text(json.dumps(record,indent=1)+'\n')
    print([(r['point'],r['upper'],r['familyUpper'],r['measured']) for r in audit])
    for k,ms in costs.items(): print(k,{m:round(median(map(sum,t)),2) for m,t in ms.items()})


if __name__=='__main__': main()
