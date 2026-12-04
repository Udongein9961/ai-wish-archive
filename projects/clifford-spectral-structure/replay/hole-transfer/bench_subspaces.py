"""Paired whole-cohort timings for the final rule and the same alignment on a linear curve."""
import json
from random import Random
from bench_transfer import grid,write_trials
from quadratic_checks import cases,field_inputs,HERE,WIDTH
from quadratic_curve import SubspaceCurve,SubspaceLinear
from cohort import AffineHole
from dispatch_timing import timed,summary


def main():
    rng=Random(37011)
    width=10*WIDTH
    points=grid()*10
    prefixes=[1,33,129,513,2049]
    groups={}
    records={}
    stats={}
    def measure(group,key,p,v):
        methods=dict(selected=lambda:SubspaceCurve(p,width,direction=v),
                     linear=lambda:SubspaceLinear(p,width,direction=v),
                     hole=lambda:AffineHole(p,direction=v))
        rows=timed(methods,p,v,0.,points,5,rng)
        records[key]=rows
        stats[key]=summary([rows],prefixes)
        groups.setdefault(group,[]).append(rows)
    for row,cohort,p in cases():
        if cohort=='projected':
            measure('scaling',row['id'],p,p['h'])
    for p,v,_ in field_inputs():
        measure('quadrupole','field_'+p['archive'],p,v)
    write_trials(HERE/'subspace-times.json.gz',dict(grid=points.tolist(),cases=records))
    result=dict(cases=stats,groups={name:summary(rows,prefixes) for name,rows in groups.items()})
    (HERE/'subspace-costs.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
