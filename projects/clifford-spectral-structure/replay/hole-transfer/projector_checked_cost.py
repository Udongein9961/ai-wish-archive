"""End-to-end cost including the chosen proof before the first returned projector."""
from fractions import Fraction as F
import gc
import gzip
import json
from hashlib import sha256
from random import Random
from time import perf_counter_ns
import numpy as np
import pyscf
from projector_response import (CLUSTERS,BUDGET,SPAN,Direct,Frames,assemble,probe,
    root_anchor,graph_model,orth_output,polynomial,test_bounds)
from projector_fast_audit import check_model
from projector_transfer import Snapshots,half_field
from projector_bench import HERE,cases,grid,axial_dipole,reference,stats


def uncertified(bank,ts,refs):
    """Measure the discarded graph polynomial on exactly the failed leaf and grid."""
    peak=np.zeros(3)
    excluded=0
    gap_rejections=0
    left=-SPAN
    for right,row in zip(bank.ends,bank.rows,strict=True):
        if row is None:
            mid,width=(left+right)*.5,(right-left)*.5
            a=root_anchor(bank.h,bank.v,mid,width)
            u=a['u']
            s=u.T@(a['step']@u)
            ms=[graph_model(a['d'],u,s,sl,4) for sl in CLUSTERS]
            if not all(m is not None for m in ms):
                left=right
                continue
            gap_rejections+=int(test_bounds(a,ms,False) is None)
            for i in np.flatnonzero(((ts>=left) if left==-SPAN else (ts>left))&(ts<=right)):
                x=(ts[i]-mid)/width
                a0,b0,strength=orth_output(*(polynomial(m[0],x) for m in ms),bank.o)
                r=refs[i]
                errors=np.array([np.linalg.norm(a0-r[0],2),np.linalg.norm(b0-r[1],2),abs(strength-r[2])])
                peak=np.maximum(peak,errors)
                excluded+=int(max(errors)>BUDGET)
        left=right
    return dict(max=peak.tolist(),pointsOverBudget=excluded,nonpositiveGapOrFloor=gap_rejections)


def main():
    assert pyscf.lib.num_threads()==1
    rng=Random(67012)
    ts=grid()*10
    raw,details={},{}
    for tag,name,p,src in [*cases(),*half_field()]:
        o=axial_dipole(p,name)[0] if tag.startswith('H8') else probe(p)
        refs=reference(p,ts,o)
        methods={'subset':lambda:Direct(*assemble(p),o),
                 'graph':lambda:Frames(*assemble(p),o,4,6),
                 'snapshots':lambda:Snapshots(*assemble(p),o)}
        runs=[]
        records={}
        for rep in range(3):
            order=list(methods)
            rng.shuffle(order)
            run={}
            for m in order:
                gc.collect()
                start=perf_counter_ns()
                bank=methods[m]()
                audit_start=perf_counter_ns()
                proofs=None if m=='subset' else check_model(bank)
                stop=perf_counter_ns()
                steps=[]
                worst=np.zeros(3)
                for t,ref in zip(ts,refs,strict=True):
                    tick=perf_counter_ns()
                    a,b,s=bank.values(t)
                    steps.append((perf_counter_ns()-tick)*1e-6)
                    if rep==0:
                        err=[np.linalg.norm(a-ref[0]),np.linalg.norm(b-ref[1]),abs(s-ref[2])]
                        assert np.isfinite(err).all()
                        worst=np.maximum(worst,err)
                run[m]=dict(prep=(stop-start)*1e-6,audit=(stop-audit_start)*1e-6,query=steps)
                if rep==0:
                    assert max(worst)<BUDGET
                    records[m]=dict(empirical=worst.tolist(),proof=proofs)
            runs.append(run)
        for m in ('graph','snapshots'):
            bank=methods[m]()
            independent=check_model(bank,verify=True)
            assert independent==records[m]['proof']
            records[m]['ends']=bank.ends
            if m=='graph' and any(x is None for x in bank.rows):
                records[m]['discarded']=uncertified(bank,ts,refs)
        raw[name]=runs
        details[name]=dict(tag=tag,checks=records,stats=stats([runs]))
        print(tag,name,flush=True)
    groups={tag:stats([raw[k] for k,v in details.items() if v['tag']==tag])
            for tag in ('C2','CH2','H8field','H8half')}
    files=('projector_response.py','projector_fast_audit.py','projector_transfer.py','projector_checked_cost.py')
    result=dict(seed=67012,rounds=3,hashes={f:sha256((HERE/f).read_bytes()).hexdigest() for f in files},
                cases=details,groups=groups)
    (HERE/'projector-checked.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    with gzip.open(HERE/'projector-checked-times.json.gz','wt') as f:
        json.dump(dict(grid=ts.tolist(),cases=raw),f,separators=(',',':'),allow_nan=False)


if __name__=='__main__':
    main()
