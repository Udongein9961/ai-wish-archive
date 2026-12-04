"""Time full 36-state spectra across the transfer inputs, including both rank searches."""
from statistics import median
from time import perf_counter_ns
import json
import random
from data import HERE,ROOT,cases,assemble,freeze_check,np
from scipy.linalg import eigh
from planes import propose
from plane_experiment import block_eigenvalues
from bench import build_spin,numeric
from proof import certify,integer_h,integers,SCALE


def parity_labels():
    out={}
    for path in sorted((ROOT/'raw/recirq/h_6_sto-3g').rglob('*.hdf5')):
        d=path.parent;s=np.load(d/'overlap.npy');h=np.load(d/'h_core.npy')
        _,c=eigh(h,s)
        parity=c.T@s@c[::-1,:]
        signs=np.sign(np.diag(parity))
        assert max(np.abs(parity-np.diag(signs)).ravel())<1e-10
        out[float(d.name.split('_')[-1])]=signs
    return out


def step(case,mode,state,signs):
    h=assemble(case)
    if mode=='spin':
        if 'spin' not in state: state['spin']=build_spin()
        parts=[np.linalg.eigvalsh(u@h@u.T) for u in state['spin']]
    elif mode=='givenReversal':
        parity=np.kron(signs,signs)
        parts=[np.linalg.eigvalsh(h[np.ix_(parity==k,parity==k)]) for k in (-1,1)]
    elif mode=='dense':
        return np.linalg.eigvalsh(h),0
    else:
        exact=integer_h(case) if mode=='strict' else None
        for rank in (2,3):
            fit=propose(h,rank)
            ok=certify(exact,fit)['accepted'] if mode=='strict' else numeric(h,fit)['accepted']
            if ok:
                v=integers(fit['v']).astype(float)/SCALE if mode=='strict' else fit['v']
                return np.sort(np.concatenate(block_eigenvalues(h,v))),rank
        return np.linalg.eigvalsh(h),0
    return np.sort(np.concatenate(parts)),0


if __name__=='__main__':
    freeze_check();labels=parity_labels();inputs=list(cases(True))
    rng=random.Random(66401);out={}
    for name in ('CH2','FeS','H6'):
        seq=sorted((p,z) for kind,p,z in inputs if kind==name)
        refs=[np.linalg.eigvalsh(assemble(z)) for p,z in seq]
        modes=['dense','spin','auto','strict']+(['givenReversal'] if name=='H6' else [])
        costs={mode:[] for mode in modes};decision={}
        for _ in range(9):
            rng.shuffle(modes)
            for mode in modes:
                start=perf_counter_ns();state={};ts=[];ranks=[]
                for (p,z),ref in zip(seq,refs,strict=True):
                    if ts: start=perf_counter_ns()
                    vals,rank=step(z,mode,state,labels.get(p))
                    ts.append((perf_counter_ns()-start)/1e6);ranks.append(rank)
                    assert max(abs(ref-vals))<1.01e-10
                costs[mode].append(ts);decision[mode]=ranks
        out[name]=dict(times=costs,ranks=decision)
        print(name,{k:round(median(map(sum,v)),3) for k,v in costs.items()})
    (HERE/'transfer-costs.json').write_text(json.dumps(out,indent=1)+'\n')
