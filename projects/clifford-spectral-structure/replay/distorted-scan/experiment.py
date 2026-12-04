from common import HERE,LOCK,check_lock
from chemistry import Determinants,JordanWigner
from packed import Packed
from bank import Bank
from gather import Gather,Boundary
from scan import (np,Layout,Solver,CsrSolver,group_ids,sectors,BlockSpectrum)
from scipy.sparse import csr_matrix
import argparse
import gzip
import hashlib
import json
import platform
import random
import tracemalloc
from statistics import median
from time import perf_counter_ns


def load(name):
    return json.loads(gzip.decompress((HERE/name).read_bytes()))


def make(method):
    if method=='frozen': return Gather()
    if method=='packed': return Packed()
    if method in ('bank','bank_plain'): return Bank(method=='bank')
    if method=='csr': return CsrSolver()
    return Solver(method)


def audit(frames,matrices):
    fr,packed,bank,plain=Gather(),Packed(),Bank(),Bank(False)
    records=[]
    bases=None
    references=[]
    for s,a in zip(frames,matrices):
        assert np.max(abs(a-a.T))<1e-11
        ref=np.sort(np.linalg.svd(a,compute_uv=False))
        references.append(ref)
        p=Layout(s)
        c=p.coefficients(s)
        h=p.scatter(p.synthesize(c))
        mismatch=float(np.max(abs(h-a)))
        assert mismatch<1e-10
        q=[float(x).as_integer_ratio() for x in c]
        den=max(d for _,d in q)
        exact=p.scatter(p.synthesize(np.array([n*(den//d) for n,d in q],dtype=object)))
        def row(cut):
            return int(np.where(cut,abs(exact),0).sum(axis=1).max())
        old_bound=old_row=None
        if fr.groups is not None:
            old_bound=Boundary(p,fr.cut).bound(c,p.synthesize(c))
            previous=row(fr.cut)
            old_row=previous/den
            top,bot=old_bound.as_integer_ratio()
            assert previous*bot<=den*top
        v,event,layout=fr.step(s)
        vp,ev,_=packed.step(s)
        assert ev==event and np.array_equal(fr.cut,packed.cut) and fr.b==packed.b
        err=float(abs(v-ref).max())
        assert max(err,float(abs(vp-ref).max()))<=1e-9*max(1.,ref[-1])
        after=row(fr.cut)
        top,bot=fr.b.as_integer_ratio()
        assert after*bot<=den*top
        bv,be,_=bank.step(s)
        pv,pe,_=plain.step(s)
        assert max(float(abs(vv-ref).max()) for vv in (bv,pv))<1e-9*max(1.,ref[-1])
        bank_row=row(bank.cut)
        top,bot=bank.b.as_integer_ratio()
        assert bank_row*bot<=den*top
        assert np.array_equal(bank.cut,plain.cut) and be==pe
        fresh=sectors(abs(h)>2**-42*max(1.,abs(h).max())/p.size)
        if bases is None: bases=BlockSpectrum(fresh)
        blind_error=float(abs(bases(h)-ref).max())
        records.append(dict(id=s['id'],event=event,layout=layout,terms=len(c),blocks=len(fr.groups),
            fresh=len(fresh),oldBound=old_bound,oldRow=old_row,bound=fr.b,row=after/den,
            firstPartitionError=blind_error,maxAbsError=err,relative=err/max(1.,ref[-1]),
            matrixError=mismatch,blockEntries=len(packed.batch.buf),denseEntries=p.size**2,
            bankBlocks=len(bank.groups),bankEvent=be,bankSkipped=bank.skips,bankBound=bank.b,bankRow=bank_row/den))
    return records,references


def timed(method,frames,jw=None,det=None):
    times=[]
    t0=perf_counter_ns()
    if method=='det_cold': det=Determinants(4)
    if method=='jw_cold': jw=JordanWigner(4)
    model=make('frozen' if method.startswith('jw_') else method)
    for s in frames:
        t=t0 if not times else perf_counter_ns()
        if method.startswith('det_'):
            det.spectrum(s['v'])
        elif method.startswith('jw_'):
            model.step(jw.case(s['v']))
        else:
            model.step(s)
        times.append((perf_counter_ns()-t)/1e6)
    return times


def memory(method,frames):
    solver=make(method)
    solver.step(frames[0])
    peaks=[]
    tracemalloc.start()
    for s in frames[1:]:
        initial=tracemalloc.get_traced_memory()[0]
        tracemalloc.reset_peak()
        solver.step(s)
        peaks.append(tracemalloc.get_traced_memory()[1]-initial)
    tracemalloc.stop()
    return dict(median=int(median(peaks)),max=max(peaks))


def bench(name,frames,matrices,water=False):
    audit_rows,refs=audit(frames,matrices)
    methods=['frozen','packed','bank','bank_plain','float_packed','float_rebuild','spin_parity','whole']
    jw=det=None
    if water:
        jw,det=JordanWigner(4),Determinants(4)
        methods+=['det_ready','jw_ready','det_cold','jw_cold']
    else:
        methods+=['csr']
    errors={}
    for k in methods:
        mod=make('frozen' if k.startswith('jw_') else k)
        ds=[]
        for s,ref in zip(frames,refs):
            if k.startswith('det_'): v=det.spectrum(s['v'])
            elif k.startswith('jw_'): v=mod.step(jw.case(s['v']))[0]
            else: v=mod.step(s)[0]
            ds.append(abs(v-ref).max()/max(1.,ref[-1]))
        errors[k]=float(max(ds))
        assert errors[k]<1e-9,(name,k,errors[k])
        timed(k,frames,jw,det)
    rounds={k:[] for k in methods}
    rng=random.Random(370151)
    for _ in range(9):
        rng.shuffle(methods)
        for k in methods:
            rounds[k].append(timed(k,frames,jw,det))
    stats={}
    for k,rs in rounds.items():
        stats[k]=dict(first=median(r[0] for r in rs),later=median(sum(r[1:]) for r in rs),
                      total=median(sum(r) for r in rs),relative=errors[k],roundMs=rs)
    mem={k:memory(k,frames) for k in ('frozen','packed')}
    print(name,len(frames),'builds',[(p['id'],p['blocks']) for p in audit_rows if p['event']=='build'],
          'times',{k:round(v['total'],2) for k,v in stats.items()},flush=True)
    return dict(points=audit_rows,times=stats,allocations=mem)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--development',action='store_true')
    args=parser.parse_args()
    check_lock()
    h=load('heh.json.gz')
    w=load('water.json.gz')
    if args.development: w=[r for r in w if r['id']<513]
    f=[dict(s,id=s['distance']) for s in h]
    a=[csr_matrix((s['csr'][2],s['csr'][1],s['csr'][0]),shape=s['shape']).toarray() for s in h]
    result=dict(locked=LOCK,seed=370151,python=platform.python_version(),numpy=np.__version__,
                inputs={k:hashlib.sha256((HERE/k).read_bytes()).hexdigest() for k in ('water.json.gz','heh.json.gz','water_monomer.xyz')})
    result['HeH+']=bench('HeH+',f,a)
    jw,det=JordanWigner(4),Determinants(4)
    frames=[]; matrices=[]
    for s in w:
        v=np.array(s['integrals'])
        frames.append(dict(jw.case(v),id=s['id'],v=v))
        matrices.append(det.matrix(v))
    result['H2O']=bench('H2O',frames,matrices,True)
    file='development.json' if args.development else 'results.json'
    (HERE/file).write_text(json.dumps(result,indent=1)+'\n',encoding='utf-8')


if __name__=='__main__':
    main()
