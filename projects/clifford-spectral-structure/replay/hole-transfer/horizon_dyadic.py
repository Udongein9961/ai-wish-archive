"""Place cost probes on a subdivision branch, with the original solver untouched."""
import json
from hashlib import sha256
from pathlib import Path
from random import Random
from statistics import median
from horizon_probe import (COUNT, MS_PER_LEAF, step_ms, measured, ARTIFACT, SPAN, HERE, Probe,
                           ClusterPencil, FixedPencil, from_assembled, choose, inputs, grid, np,
                           trial, audit_blocks, fixed_cap, full)


def dyadic(p,v):
    fixed=FixedPencil(p,SPAN,direction=v)
    for leaves in (4,8,16):
        width=SPAN/leaves
        # Follow the child containing +SPAN/3, as in bisection from [-SPAN,SPAN].
        lo=-SPAN+int((SPAN/3+SPAN)/(2*width))*2*width
        mid=lo+width
        probe=Probe.__new__(Probe)
        probe.h,probe.v,probe.e=fixed.h+mid*fixed.v,fixed.v,fixed.e
        probe.construct(width)
        seg=probe.segments[0]
        if seg is None:
            continue
        local_ts=np.linspace(-width,width,9)
        global_ts=mid+local_ts
        fixed.values(mid,fixed.e)
        probe.values(0.,probe.e)
        deltas=[]
        for i in range(4):
            if i%2==0:
                direct=step_ms(fixed,global_ts)
                approx=step_ms(probe,local_ts)
            else:
                approx=step_ms(probe,local_ts)
                direct=step_ms(fixed,global_ts)
            deltas.append(direct-approx)
        saving=COUNT*median(deltas)-leaves*MS_PER_LEAF
        info=dict(leaves=leaves,mid=mid,sizes=list(map(len,seg.groups)),predictedSaving=saving)
        if saving>0:
            return ('local',from_assembled(ClusterPencil,fixed,SPAN)),info
        return ('fixed',fixed),info
    return ('fixed',fixed),dict(leaves=None)


def summary(cases):
    a={m:np.array([[r[m]['ms'][str(COUNT)] for r in c['runs']] for c in cases])
       for m in cases[0]['runs'][0]}
    winners=[min(('fixed','local'),key=lambda m:median(a[m][i])) for i in range(len(cases))]
    totals={m:v.sum(axis=0) for m,v in a.items()}
    return dict(ms={m:median(v) for m,v in totals.items()},bestByCase=winners,
        wins={m:int(sum(totals['dyadic']<v)) for m,v in totals.items() if m!='dyadic'},
        correct={m:sum(run[m]['route']==w for c,w in zip(cases,winners,strict=True) for run in c['runs'])
                 for m in ('dyadic','center','shape')})


def main():
    axes={'replay':(1,0,0),'transverseAzimuth':(1,1,0),'xz70':(np.sin(np.deg2rad(70)),0,np.cos(np.deg2rad(70)))}
    rng=Random(91297)
    ts=grid()*10
    records=json.loads(ARTIFACT.read_bytes())['records']
    cases,stats={},{}
    for tag,axis in axes.items():
        cases[tag]=[]
        for p,v,digest in inputs(axis):
            refs=[full(p['h']+t*v,p['g'],p['e'],p['a'],p['b']) for t in ts]
            decisions=[]
            def selected():
                bank,info=dyadic(p,v)
                decisions.append(info)
                return bank
            factories=dict(fixed=lambda:('fixed',FixedPencil(p,SPAN,direction=v)),
                           local=lambda:('local',ClusterPencil(p,SPAN,direction=v)),
                           shape=lambda:choose(records,p,v,COUNT,False),
                           center=lambda:measured(p,v)[0],dyadic=selected)
            runs=[]
            for _ in range(5):
                order=list(factories)
                rng.shuffle(order)
                runs.append({m:trial(factories[m],COUNT,ts,refs,p['e']) for m in order})
            cases[tag].append(dict(r=p['r'],archive=digest,runs=runs,decisions=decisions,
                fixedProof=fixed_cap(factories['fixed']()[1]),localProof=audit_blocks(factories['local']()[1])))
        stats[tag]=summary(cases[tag])
        print(tag,stats[tag],flush=True)
    stats['newOnly']=summary(cases['transverseAzimuth']+cases['xz70'])
    data=dict(axes={k:list(v) for k,v in axes.items()},seed=91297,rounds=5,count=COUNT,
        sourceHash=sha256(Path(__file__).read_bytes()).hexdigest(),cases=cases,summary=stats)
    (HERE/'horizon-dyadic-results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
