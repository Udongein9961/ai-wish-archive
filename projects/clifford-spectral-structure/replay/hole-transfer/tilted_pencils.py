"""Transfer the frozen models to a quadrupole tilted 45 degrees away from the bond."""
import json
from random import Random
from bench_transfer import grid,write_trials
from dispatch_timing import timed,summary
from cohort import AffineHole,ROOT
from pencil_checks import (HERE,WIDTH,np,coverage,SubspaceCurve,RepairedCurve,ClusterPencil,
                          CenterPencil,FixedPencil,fixed_cap,audit_blocks)
from scan_geometries import points,quadrupole


def main():
    rng=Random(9421)
    ts=grid()*10
    width=10*WIDTH
    catalog=json.loads((ROOT/'two-hole-study/catalog.json').read_bytes())
    hashes={r['id']:r['integral_sha256'] for r in catalog['datasets']}
    axis=np.array([1.,0.,1.])/np.sqrt(2)
    trials={}
    stats={}
    prefixes=[1,33,129,513,2049]
    for original in points()['N2']:
        p=dict(original,a=5,b=1)
        v,digest=quadrupole(p,hashes,axis=axis)
        methods=dict(selected=lambda:ClusterPencil(p,width,direction=v),
                     scalar=lambda:RepairedCurve(p,width,direction=v),old=lambda:SubspaceCurve(p,width,direction=v),
                     fixed=lambda:FixedPencil(p,width,direction=v),center=lambda:CenterPencil(p,width,direction=v),
                     hole=lambda:AffineHole(p,direction=v))
        rows=timed(methods,p,v,0.,ts,3,rng)
        name=str(p['r'])
        block=methods['selected']()
        trials[name]=rows
        stats[name]=dict(cost=summary([rows],prefixes),blocks=coverage(block),proof=audit_blocks(block),
                         scalar=coverage(methods['scalar']()),old=coverage(methods['old']()),hash=digest,
                         center=fixed_cap(methods['center']()),fixed=fixed_cap(methods['fixed']()))
    write_trials(HERE/'tilted-times.json.gz',dict(grid=ts.tolist(),cases=trials))
    (HERE/'tilted-costs.json').write_text(json.dumps(dict(axis=axis.tolist(),group=summary(list(trials.values()),prefixes),
                                               cases=stats),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
