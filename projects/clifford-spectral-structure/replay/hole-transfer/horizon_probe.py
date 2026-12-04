"""Follow-up after the transverse misses. Measure the query kernels on a certified leaf."""
import json
from hashlib import sha256
from pathlib import Path
from random import Random
from statistics import median
from time import perf_counter_ns

from horizon_bench import trial
from horizon_policy import (ARTIFACT, SPAN, HERE, Probe, ClusterPencil, FixedPencil,
                            from_assembled, choose, inputs, grid, np)
from pencil_checks import audit_blocks, fixed_cap, full


AXES = {'transverseReplay': (1,0,0), 'nearTransverse': (1,0,np.tan(np.pi/36)),
        'obliqueNew': (2,1,2)}
MS_PER_LEAF = 1.745225  # Median local preparation time per leaf in the 24 training pencils.
COUNT = 2049


def step_ms(model, ts):
    start = perf_counter_ns()
    for t in ts:
        model.values(t,model.e)
    return (perf_counter_ns()-start)*1e-6/len(ts)


def measured(p,v):
    fixed = FixedPencil(p,SPAN,direction=v)
    for leaves in (4,8,16):
        probe = from_assembled(Probe,fixed,SPAN/leaves)
        if probe.segments[0] is None:
            continue
        ts = np.linspace(-probe.width,probe.width,9)
        # Warm both, then alternate which is measured first.
        for m in (fixed,probe):
            m.values(0.,m.e)
        deltas = []
        for i in range(4):
            if i%2==0:
                direct = step_ms(fixed,ts)
                approx = step_ms(probe,ts)
            else:
                approx = step_ms(probe,ts)
                direct = step_ms(fixed,ts)
            deltas.append(direct-approx)
        saving = COUNT*median(deltas)-leaves*MS_PER_LEAF
        if saving>0:
            return ('local',from_assembled(ClusterPencil,fixed,SPAN)), (leaves,saving)
        return ('fixed',fixed), (leaves,saving)
    return ('fixed',fixed), (None,None)


def aggregate(cases):
    out = {}
    for name in cases[0]['runs'][0]:
        a=np.array([[r[name]['ms'][str(COUNT)] for r in c['runs']] for c in cases])
        out[name]=a.sum(axis=0)
    correct=[]
    for c in cases:
        winner=min(('fixed','local'),key=lambda m:median(r[m]['ms'][str(COUNT)] for r in c['runs']))
        correct.append(sum(r['measured']['route']==winner for r in c['runs']))
    return dict(ms={m:median(v) for m,v in out.items()},correctPerCase=correct,
                pairedWins={m:int(sum(out['measured']<v)) for m,v in out.items() if m!='measured'},
                pairedDelta={m:median(out['measured']-v) for m,v in out.items() if m!='measured'})


def main():
    frozen=json.loads(ARTIFACT.read_bytes())
    rng=Random(71143)
    ts=grid()*10
    cases,stats={},{}
    for name,axis in AXES.items():
        cases[name]=[]
        for p,v,digest in inputs(axis):
            refs=[full(p['h']+t*v,p['g'],p['e'],p['a'],p['b']) for t in ts]
            def probe_factory():
                bank,detail=measured(p,v)
                decisions.append(detail)
                return bank
            builders=dict(measured=probe_factory,
                          fixed=lambda:('fixed',FixedPencil(p,SPAN,direction=v)),
                          local=lambda:('local',ClusterPencil(p,SPAN,direction=v)),
                          shape=lambda:choose(frozen['records'],p,v,COUNT,False),
                          auto=lambda:choose(frozen['records'],p,v,COUNT,True))
            runs,decisions=[],[]
            for _ in range(5):
                order=list(builders)
                rng.shuffle(order)
                runs.append({m:trial(builders[m],COUNT,ts,refs,p['e']) for m in order})
            cases[name].append(dict(r=p['r'],archive=digest,runs=runs,decisions=decisions,
                fixedProof=fixed_cap(builders['fixed']()[1]),localProof=audit_blocks(builders['local']()[1])))
        stats[name]=aggregate(cases[name])
        print(name,stats[name]['ms'],flush=True)
    stats['newOnly']=aggregate(cases['nearTransverse']+cases['obliqueNew'])
    data=dict(axes={k:list(v) for k,v in AXES.items()},sourceHash=sha256(Path(__file__).read_bytes()).hexdigest(),
              trainingHash=sha256(ARTIFACT.read_bytes()).hexdigest(),msPerLeaf=MS_PER_LEAF,
              rounds=5,count=COUNT,seed=71143,cases=cases,summary=stats)
    (HERE/'horizon-probe-results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
