"""Replay decisions from clocks and compare installed stages with fresh solves."""
from hashlib import sha256
import json
import numpy as np
from projector_bench import HERE,reference
from projector_online import DEPTHS,PRICES
from projector_online_bench import HORIZONS,ROUNDS,inputs,make,summarize
from projector_refine import Refine
from projector_refine_bench import fields
from projector_response import assemble
from projector_two_sided_bench import errors


def main():
    result=json.loads((HERE/'projector-online.json').read_bytes())
    for filename,digest in result['hashes'].items():
        assert sha256((HERE/filename).read_bytes()).hexdigest()==digest
    report={}
    raw=np.load(HERE/'projector-online-times.npz',allow_pickle=False)
    assert np.array_equal(np.sort(raw['mixed_stream']),np.sort(raw['edgeFirst_stream']))
    for tag,_,p,o,ts in inputs():
        case=result['cases'][tag]
        assert np.array_equal(ts,raw[tag+'_stream'])
        assert json.loads(json.dumps(summarize(raw,tag)))==case['stats']
        h,v=assemble(p)
        current,training=Refine.progressive(h,v,o)
        fixed={0:make('subset',h,v,o)}
        for depth in DEPTHS:
            fresh=make('d'+str(depth),h,v,o)
            actual=next(training)
            assert fresh.certificate_record()==current.certificate_record()
            fixed[depth]=fresh
            if min(current.lookup)>=0:
                break
        training.close()
        sample=set(np.linspace(0,len(ts)-1,513,dtype=int))
        sample.update(k-1 for k in HORIZONS if k<=len(ts))
        route_counts=[]
        for rep,run in enumerate(case['runs']):
            ticks=raw[f'{tag}_{rep}_online']
            charges=raw[f'{tag}_{rep}_charge']
            assert ticks[0]>=run['prepNs']['online']>0 and np.all(charges>=0)
            begin=0
            for stage,event in enumerate(run['events']):
                idx=event['query']-1
                before=np.cumsum(charges[begin:idx])
                assert len(before) and before[-1]==event['credit'] and before[-1]>=PRICES[stage]
                assert len(before)==1 or before[-2]<PRICES[stage]
                assert ticks[idx]-ticks[idx-1]>=event['ns']>0
                assert event['nodes']==sum(s['newNodes'] for s in fixed[DEPTHS[stage]].stages)
                sample.update(range(max(0,idx-2),min(len(ts),idx+3)))
                begin=idx
            done=(len(run['events'])==len(DEPTHS) or
                  (run['events'] and min(fixed[DEPTHS[len(run['events'])-1]].lookup)>=0))
            if done:
                assert charges[begin:].sum()==0
            elif begin<len(ts):
                assert charges[begin:-1].sum()<PRICES[len(run['events'])]
            boundaries=[0,*[e['query']-1 for e in run['events']],len(ts)]
            counts=[]
            for stage,(lo,hi) in enumerate(zip(boundaries,boundaries[1:])):
                if stage:
                    s=fixed[DEPTHS[stage-1]]
                    misses=np.asarray(s.lookup)[np.searchsorted(s.ends,ts[lo:hi])]<0
                    assert np.all(charges[lo:hi][~misses]==0)
                    direct=int(np.count_nonzero(misses))
                else:
                    direct=hi-lo
                counts.append(dict(total=hi-lo,direct=direct))
            route_counts.append(counts)
        idx=np.array(sorted(sample))
        refs=reference(p,ts[idx],o)
        peak=np.zeros(3)
        for rep,run in enumerate(case['runs']):
            changes=np.array([e['query']-1 for e in run['events']],dtype=int)
            stages=np.searchsorted(changes,idx,side='right')
            for i,stage,ref in zip(idx,stages,refs,strict=True):
                depth=DEPTHS[stage-1] if stage else 0
                peak=np.maximum(peak,errors(fixed[depth].values(ts[i]),ref,op=True))
        assert max(peak)<1e-6
        method_peaks={}
        for label in ('subset','evr','d2','d3','d4','d18','snap5'):
            solver=make(label,h,v,o)
            values=np.max([errors(solver.values(t),ref,op=True)
                           for t,ref in zip(ts[idx],refs,strict=True)],axis=0)
            assert max(values)<1e-6
            method_peaks[label]=values.tolist()
        report[tag]=dict(probes=len(idx),peak=peak.tolist(),freshDepths=list(fixed),
                         fixedMethodPeaks=method_peaks,stageTraffic=route_counts)
        print(tag,report[tag],flush=True)
    archived=json.loads((HERE/'projector-refine-wide.json').read_bytes())['cases']
    for name,p,o in fields():
        if name in archived:
            regenerated=Refine(*assemble(p),o,4,18,reuse=True,weyl=True).certificate_record()
            assert json.loads(json.dumps(regenerated))==archived[name]['certificate']
    report['priorCertificates']=list(archived)
    (HERE/'projector-online-verify.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
