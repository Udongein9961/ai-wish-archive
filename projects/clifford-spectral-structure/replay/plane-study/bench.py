"""Paired first and repeated full-spectrum costs, from the same native integrals."""
from time import perf_counter_ns
from statistics import median
import json
import random
from data import HERE,assemble,cases,freeze_check,load,np
from planes import BUDGET,centered,propose,generator_residual
from proof import certify,integer_h,integers,SCALE
from plane_experiment import block_eigenvalues
from coupled import laboratory,recover


def build_spin():
    eye=np.eye(36).reshape(6,6,36)
    rows=[eye[i,i] for i in range(6)]
    pairs=[(i,j) for i in range(6) for j in range(i)]
    plus=rows+[(eye[i,j]+eye[j,i])/np.sqrt(2.) for i,j in pairs]
    minus=[(eye[i,j]-eye[j,i])/np.sqrt(2.) for i,j in pairs]
    return np.array(plus),np.array(minus)


def numeric(h,fit):
    hc=centered(h);v=fit['v']
    r=np.eye(6)-2*v@v.T
    prod=hc@np.kron(r,r)
    margin=512*np.finfo(float).eps*(1+np.linalg.norm(h,np.inf))
    upper=np.linalg.norm(prod-prod.T,np.inf)/2+margin
    if BUDGET<upper<4*BUDGET:
        upper=min(upper,np.linalg.norm(prod-prod.T,2)/2+margin)
    family=False
    if fit['j'] is not None:
        rate=np.linalg.norm(generator_residual(hc,fit['j']),np.inf)+margin
        family=upper+11*rate/7<=BUDGET
    return dict(accepted=bool(upper<=BUDGET),familyAccepted=bool(family))


def step(case,labels,mode,state):
    h=assemble(case)
    if mode=='dense': return np.linalg.eigvalsh(h),False,False
    if mode=='spin':
        if 'spin' not in state: state['spin']=build_spin()
        return np.sort(np.concatenate([np.linalg.eigvalsh(b@h@b.T) for b in state['spin']])),False,False
    exact=mode in ('strict','strictReuse','labStrict')
    native=integer_h(case) if exact else None
    check=(lambda fit:certify(native,fit)) if exact else (lambda fit:numeric(h,fit))
    fit=None;reuse=False
    if mode=='strictReuse' and 'fit' in state:
        quality=check(state['fit'])
        if quality['accepted'] and quality.get('familyAccepted'):
            fit=state['fit'];reuse=True
    if fit is None:
        if mode.startswith('lab'):
            _,_,_,_,vectors,signs=laboratory(labels,h,False)
            fit=dict(v=vectors[:,signs<0],j=None)
        elif mode=='anchored':
            pairs=labels['pairs'];_,t=recover(h,pairs)
            ang=np.arctan(t);v=np.column_stack([np.eye(6)[:,pairs[0][1]],
                      -np.sin(ang)*np.eye(6)[:,pairs[1][0]]+np.cos(ang)*np.eye(6)[:,pairs[1][1]]])
            fit=dict(v=v,j=None)
        else: fit=propose(h)
        quality=check(fit)
    if not quality['accepted']: return np.linalg.eigvalsh(h),False,False
    if mode=='strictReuse': state['fit']=fit
    v=integers(fit['v']).astype(float)/SCALE if exact else fit['v']
    return np.sort(np.concatenate(block_eigenvalues(h,v))),True,reuse


def measure():
    freeze_check()
    annotations=list(load());inputs=list(cases())
    assert [p for _,p,_ in inputs]==[a['point'] for a in annotations]
    arms=['dense','spin','lab','labStrict','anchored','auto','strict','strictReuse']
    rng=random.Random(28917);out={}
    for label,indices in [('targets',range(4,12)),('all',range(12))]:
        times={arm:[] for arm in arms};status={};errors={}
        refs={i:np.linalg.eigvalsh(assemble(inputs[i][2])) for i in indices}
        for _ in range(11):
            rng.shuffle(arms)
            for arm in arms:
                start=perf_counter_ns();state={}
                ts=[];accepted=[];reused=[];err=[]
                for i in indices:
                    if ts: start=perf_counter_ns()
                    vals,hit,used=step(inputs[i][2],annotations[i],arm,state)
                    ts.append((perf_counter_ns()-start)*1e-6)
                    accepted.append(hit);reused.append(used)
                    err.append(float(max(abs(vals-refs[i]))))
                assert max(err)<1.01e-10
                times[arm].append(ts);errors[arm]=err;status[arm]=dict(hits=accepted,reused=reused)
        out[label]=dict(times=times,status=status,errors=errors)
        for arm in sorted(times):
            rounds=times[arm]
            print(label,arm,*(round(median(f(v) for v in rounds),3) for f in (lambda v:v[0],lambda v:sum(v[1:]),sum)),
                  sum(status[arm]['hits']),sum(status[arm]['reused']))
    (HERE/'timings.json').write_text(json.dumps(out,indent=1)+'\n')


if __name__=='__main__': measure()
