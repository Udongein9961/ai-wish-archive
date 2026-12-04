"""End-to-end paired field queries, including fixed-basis and point-group competitors."""
import json
import platform
from random import Random
import pyscf
import scipy
from bench_transfer import grid,write_trials
from dispatch_timing import timed,summary
from benchmark import costs
from cohort import AffineHole
from pencil_checks import (HERE,WIDTH,np,field_inputs,PointGroup,ClusterPencil,FixedPencil,
                          CenterPencil,SubspaceCurve,RepairedCurve,audit,audit_blocks)


class BatchedPointGroup:
    def __init__(self,p,v,width):
        parts=PointGroup(p,v,width,'ao8/csf').fixed
        self.batches=[]
        for size in sorted({len(h) for h,_ in parts}):
            base,slope=zip(*[(h,s) for h,s in parts if len(h)==size])
            self.batches.append((np.stack(base),np.stack(slope)))

    def values(self,t,e):
        roots=[]
        for h,s in self.batches:
            m=h+t*s
            roots.append(m[:,0,0] if m.shape[-1]==1 else np.linalg.eigvalsh(m).ravel())
        return np.sort(np.concatenate(roots))+e


def checked(cls,p,width,v):
    bank=cls(p,width,direction=v)
    if cls is ClusterPencil:
        audit_blocks(bank)
    else:
        audit(bank)
    return bank


def compare(rows,first,other):
    difference=costs(rows,first)-costs(rows,other)
    last=np.flatnonzero(np.median(difference,axis=0)>=0)
    start=int(last[-1])+2 if last.size else 1
    return dict(sustained=start if start<=difference.shape[1] else None,
                winsFinal=int(sum(difference[:,-1]<0)))


def main():
    ts=grid()*10
    width=10*WIDTH
    rng=Random(40173)
    all_rows,details={},{}
    prefixes=[1,33,129,513,2049]
    for p,v,_ in field_inputs():
        methods=dict(selected=lambda:ClusterPencil(p,width,direction=v),
                     scalar=lambda:RepairedCurve(p,width,direction=v),old=lambda:SubspaceCurve(p,width,direction=v),
                     fixed=lambda:FixedPencil(p,width,direction=v),center=lambda:CenterPencil(p,width,direction=v),
                     known=lambda:PointGroup(p,v,width,'ao8/csf'),batchedKnown=lambda:BatchedPointGroup(p,v,width),
                     hole=lambda:AffineHole(p,direction=v))
        if p['r']==2.4:
            methods['checkedScalar']=lambda:checked(RepairedCurve,p,width,v)
        if p['r']==3.:
            methods['checkedBlocks']=lambda:checked(ClusterPencil,p,width,v)
        rows=timed(methods,p,v,0.,ts,5,rng)
        name=str(p['r'])
        stats=summary([rows],prefixes)
        stats['scalarPairs']={m:compare(rows,'scalar',m) for m in ('hole','fixed','center','selected')}
        all_rows[name]=rows
        details[name]=stats
        print(name,flush=True)
    # Only compare methods with records in every geometry.
    common=[dict(trials=[r for r in rows['trials'] if not r['mode'].startswith('checked')])
            for rows in all_rows.values()]
    write_trials(HERE/'pencil-times.json.gz',dict(grid=ts.tolist(),cases=all_rows))
    (HERE/'pencil-costs.json').write_text(json.dumps(dict(cases=details,group=summary(common,prefixes),
        runtime=[platform.processor(),platform.python_version(),np.__version__,scipy.__version__,
                 pyscf.__version__,pyscf.lib.num_threads()]),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
