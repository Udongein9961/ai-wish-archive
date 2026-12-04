"""Measure first and repeated signed spectra on the fourteen native integral records."""
from time import perf_counter_ns
from statistics import median
import json
import random
import sys
from cluster import HERE,certificate,integer_h,np
from compact import compact_certificate
from data import ROOT,assemble
from fes_study import fe_inputs
from published import pauli_matrix,occupations
from sector import hole_integrals
from bench import build_spin
from exclude import exclusion
from chemistry import pairs
sys.path.insert(0,str(ROOT))
from validate import SpinSector

from hole_matrix import fast_hole


class Determinants:
    def __init__(self):
        self.map=SpinSector(6,5,1).map
        pair=pairs(6)
        self.one=tuple(np.array(pair).T)
        self.two=tuple(np.array([(*pair[i],*pair[j]) for i,j in pairs(21)]).T)

    def matrix(self,z):
        vec=np.r_[z['e'],z['h'][self.one],z['g'][self.two]]
        return (self.map@vec).reshape(36,36)


def measurement(seq,mode,sector):
    start=perf_counter_ns()
    det=Determinants() if mode=='determinants' else None
    spin=None
    if mode=='spin' and sector=='11': spin=build_spin()
    if mode=='spin' and sector=='51':
        u=np.eye(6).ravel()/np.sqrt(6);v=u.copy();v[-1]+=1
        block=(np.eye(36)-2*np.outer(v,v)/(v@v))[:,:35]
    setup=(perf_counter_ns()-start)*1e-6
    ts=[];errors=[];statuses=[]
    for z,refs in seq:
        start=perf_counter_ns();status=None
        if sector=='11':
            if mode=='old': status=exclusion(z)['certified']
            elif mode in ('proof','compact'):
                method=compact_certificate if mode=='compact' else certificate
                c=method(integer_h(z));status=all(v['value']>1e-10 for v in c['ranks'].values())
            h=assemble(z)
            if mode=='spin':
                spectrum=np.sort(np.concatenate([np.linalg.eigvalsh(b@h@b.T) for b in spin]))
            else: spectrum=np.linalg.eigvalsh(h)
        elif mode=='determinants':
            spectrum=np.linalg.eigvalsh(det.matrix(z))
        else:
            if mode in ('proof','compact'):
                method=compact_certificate if mode=='compact' else certificate
                c=method(hole_integrals(z,True)[0]);status=all(v['value']>1e-10 for v in c['ranks'].values())
            h,shift=hole_integrals(z) if mode=='kron' else fast_hole(z)
            if mode=='spin': spectrum=np.sort(np.r_[np.linalg.eigvalsh(block.T@h@block),u@h@u])+shift
            else: spectrum=np.linalg.eigvalsh(h)+shift
        ts.append((perf_counter_ns()-start)*1e-6)
        errors.append(float(np.max(abs(spectrum-refs[sector]))));statuses.append(status)
    assert max(errors)<1e-10,(sector,mode,max(errors))
    return dict(setup=setup,steps=ts,maxError=max(errors),statuses=statuses)


def main():
    seq=[];det=Determinants()
    states,phases=occupations(True);idx=np.searchsorted(sorted(states),states)
    Max=0.
    for p,z,terms,_ in fe_inputs():
        refs={}
        for hole,tag in [(False,'11'),(True,'51')]:
            h,d=pauli_matrix(terms,hole)
            refs[tag]=np.linalg.eigvalsh(np.asarray(h/d,float))
        h,shift=fast_hole(z)
        matrix=det.matrix(z)[np.ix_(idx,idx)]*np.outer(phases,phases)
        err=np.linalg.norm(matrix-(h+shift*np.eye(36)),np.inf)
        assert err<1e-10
        Max=max(Max,float(err));seq.append((z,refs))
    rng=random.Random(50327);out={}
    for sector,modes in [('11',['dense','spin','proof','compact','old']),
                         ('51',['determinants','kron','hole','spin','proof','compact'])]:
        records={m:[] for m in modes}
        for r in range(11):
            rng.shuffle(modes)
            for mode in modes:
                if mode in ('old','proof','compact') and r>=3: continue
                records[mode].append(measurement(seq,mode,sector))
        out[sector]=records
        for mode,reps in records.items():
            print(sector,mode,*(round(median(f(v) for v in reps),4) for f in
                         [lambda v:v['setup']+v['steps'][0],lambda v:sum(v['steps'][1:]),
                          lambda v:v['setup']+sum(v['steps']),lambda v:sum(v['steps'])]),flush=True)
    (HERE/'timings.json').write_text(json.dumps(dict(records=out,assemblyMaxRowError=Max),indent=1)+'\n')


if __name__=='__main__': main()
