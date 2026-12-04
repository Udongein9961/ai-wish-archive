"""Classify the last rejected query points after additional, untimed diagnostic refinement."""
from bisect import bisect_left
from fractions import Fraction as F
import json
import numpy as np
from projector_bench import HERE,reference
from projector_refine import Refine,JetCache
from projector_refine_long import stream
from projector_refine_verify import stage_chart,cell_index
from projector_refine_bench import fields
from projector_response import assemble,polynomial,orth_output
from projector_two_sided_bench import errors
from projector_bernstein_verify import replay


def main():
    ts=stream()
    report={}
    for n,p,o in fields():
        if '2.5@' not in n:
            continue
        h,v=assemble(p)
        solver=Refine(h,v,o,4,12,False,True)
        first=[None]*len(ts)
        data=[]
        for depth,stage in enumerate(solver.stages):
            ends=[r for l,r in stage['intervals']]
            for k,t in enumerate(ts):
                if first[k] is not None:
                    continue
                i=bisect_left(ends,t)
                if i>=len(ends):
                    continue
                l,r=stage['intervals'][i]
                if l>=t and not (l==t==ts.min()):
                    continue
                chart=solver.bank[sum(len(s['intervals']) for s in solver.stages[:depth])+i][2]
                j=cell_index(t,chart['mid'],chart['width'])
                if stage['enabled'][i][j]:
                    first[k]=depth
            data.append(dict(level=depth,nodes=stage['newNodes'],remain2049=first[:2049].count(None),
                             remain16385=first.count(None)))
        idx=[k for k,s in enumerate(first) if s is None]
        expected=np.array(solver.lookup)[np.searchsorted(solver.ends,ts)]<0
        assert np.array_equal(np.flatnonzero(expected),idx)
        detail=[]
        jc=JetCache(h,v,4)
        direct=reference(p,ts[idx],o)
        for k,truth in zip(idx,direct,strict=True):
            t=ts[k]
            stage=solver.stages[-1]
            i=bisect_left([r for l,r in stage['intervals']],t)
            lr=stage['intervals'][i]
            a,models=stage_chart(h,v,lr,jc,True)
            x=(t-a['mid'])/a['width']
            d=np.linalg.eigvalsh(h+t*v)
            result=dict(index=k,t=float(t),gaps=[float(d[1]-d[0]),float(d[5]-d[4])])
            if models is not None:
                pred=orth_output(*(polynomial(y,x) for y,_ in models),o)
                result['forcedError']=errors(pred,truth,True).tolist()
                j=cell_index(t,a['mid'],a['width'])
                result['floatCaps']=stage['caps'][i][j]
                try:
                    tight=replay(h,v,*lr,j,4,chart=(a,models))
                except AssertionError as exc:
                    # Only the known nonpositive separation/floor check is a geometric refusal.
                    import traceback
                    frame=traceback.extract_tb(exc.__traceback__)[-1]
                    if frame.name!='replay' or 'min(floor,gap)>0' not in frame.line:
                        raise
                    result['exactReason']='nonpositive separation or frame floor'
                else:
                    result['rationalUpper']=str(2*tight[0]+tight[1])
            detail.append(result)
        report[n]=dict(stages=data,remaining=detail,uncoveredIntervals=sum(i<0 for i in solver.lookup))
        print(n,len(idx),[x.get('forcedError') for x in detail],flush=True)
    (HERE/'projector-refine-limit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()

