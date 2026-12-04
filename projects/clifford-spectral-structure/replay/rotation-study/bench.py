"""First solve and repeated full spectra, counting read, setup, inference and basis changes."""
import gc
import json
import platform
from random import Random
from time import perf_counter_ns
from common import HERE,np,points
from engine import Engine
import pyscf
import scipy


def load_for(path,method):
    mode=method.split('+')[0]
    with np.load(path,allow_pickle=False) as z:
        if mode=='upstream':
            p={k:z[k] for k in ('canonicalH','canonicalG','orbitalIrreps')}
            p.update(h=p['canonicalH'],g=p['canonicalG'],canonicalMap=None)
        else:
            keys=['h','g']
            if mode=='lab':
                keys+=['projectors']
            if mode=='known':
                keys+=['canonicalMap','orbitalIrreps']
            p={k:z[k] for k in keys}
        for key in ('a','b','e'):
            p[key]=z[key].item()
    return p


def measure(family,seq,extra=False):
    methods=['whole','graph','frozen','one','align','sector','reuse','refined']
    if len(seq[0]['projectors']):
        methods+=['lab']
    if 'canonicalMap' in seq[0]:
        methods+=['known','upstream']
    if seq[0]['a']==seq[0]['b']:
        methods += [x+'+spin' for x in ('whole','graph','frozen','one','align','sector','refined','lab','known','upstream') if x in methods]
    if extra:
        reference='refined+spin' if seq[0]['a']==seq[0]['b'] else 'refined'
        methods=[reference,'whole+csf','refined+csf']
        if len(seq[0]['projectors']):
            methods.append('lab+csf')
        if 'canonicalMap' in seq[0]:
            methods+=['upstream+csf','upstream+spin']
    rng=Random(93415);records=[]
    for rep in range(7):
        rng.shuffle(methods)
        for name in methods:
            gc.collect()
            engine=None;total=[];read=[];err=0.
            for case in seq:
                path=HERE/'cases'/f"{family}_{case['r']:.4f}.npz"
                start=perf_counter_ns()
                p=load_for(path,name)
                loaded=perf_counter_ns()
                if engine is None:
                    engine=Engine(len(p['h']),p['a'],p['b'],name)
                vals=engine.solve(p)
                end=perf_counter_ns()
                err=max(err,float(max(abs(case['ref']-vals))))
                total.append((end-start)*1e-6)
                read.append((loaded-start)*1e-6)
            assert err<1e-9,(family,name,err)
            records.append(dict(rep=rep,method=name,total=total,read=read,maxError=err))
        print(family,rep+1,flush=True)
    return records


if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser()
    cli.add_argument('--csf',action='store_true')
    extra=cli.parse_args().csf
    results={k:measure(k,v,extra) for k,v in points().items()}
    results['runtime']=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                            pyscf=pyscf.__version__,threads=pyscf.lib.num_threads(),cpu=platform.processor())
    (HERE/('spin-timings.json' if extra else 'timings.json')).write_text(json.dumps(results,indent=1)+'\n')
