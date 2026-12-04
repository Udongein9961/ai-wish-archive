"""Give competing scan solvers access to either N2 representation in the same source archive."""
import gc
import json
from random import Random
from time import perf_counter_ns

from common import HERE,ROOT,np,points
from engine import Engine
from summarize import describe


def main():
    cases=points()['N2']
    directory=ROOT/'orbital-scan/raw/bqc'
    fields={
        'natural':('selected_frame_one_body','selected_frame_two_body'),
        'final':('one_body_integrals','two_body_integrals'),
    }
    records=[]
    order=[(frame,mode) for frame in fields for mode in ('whole+spin','frozen+spin','align+spin')]
    rng=Random(34771)
    for rep in range(7):
        rng.shuffle(order)
        for frame,mode in order:
            gc.collect()
            detector=None
            total,read=[],[]
            largest=0.
            for p in cases:
                path=directory/p['archive']/'inputs/source_integrals.npz'
                begin=perf_counter_ns()
                with np.load(path,allow_pickle=False) as archive:
                    h,g=[archive[name] for name in fields[frame]]
                    e=archive['core_constant'].item()
                loaded=perf_counter_ns()
                if detector is None:
                    detector=Engine(len(h),p['a'],p['b'],mode)
                spectrum=detector.solve(dict(h=h,g=g,e=e))
                end=perf_counter_ns()
                largest=max(largest,float(max(abs(spectrum-p['ref']))))
                total.append((end-begin)*1e-6)
                read.append((loaded-begin)*1e-6)
            assert largest<1e-9
            records.append(dict(method=f'{frame}/{mode}',rep=rep,total=total,read=read,maxError=largest))
    stats,_=describe(records)
    (HERE/'publisher-frames.json').write_text(json.dumps(dict(summary=stats,records=records),indent=1)+'\n')
    for name in sorted(stats,key=lambda method:stats[method]['total']):
        s=stats[name]
        print(name,round(s['first'],2),round(s['later'],2),round(s['total'],2),s['q'])


if __name__=='__main__':
    main()
