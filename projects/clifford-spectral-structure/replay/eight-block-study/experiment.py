"""Assemble a replayable certificate and find the narrow avoided crossing independently."""
import json
from hashlib import sha256
from model import HERE,inputs,np
from scipy.optimize import brentq
from coverage import Certified
from common import full


def locate(sec,i,j,k,l,interval):
    def gap(t):
        a,b=sec.parts[i]
        c,d=sec.parts[j]
        return np.linalg.eigvalsh(a+t*b)[k]-np.linalg.eigvalsh(c+t*d)[l]
    return float(brentq(gap,*interval,xtol=1e-16))


def archive(bank):
    arrays=dict(w=bank.w,native0=bank.native[0],native1=bank.native[1])
    manifest=[]
    for i,(sec,entry,nodes) in enumerate(zip(bank.model.sectors,bank.sectors,bank.nodes,strict=True)):
        base='s'+str(i)+'_'
        for name in ('h','slope','d','ds'):
            arrays[base+name]=getattr(sec,name)
        ts=sorted(nodes)
        for j,t in enumerate(ts):
            arrays[base+'q'+str(j)]=nodes[t]
        manifest.append(dict(times=ts,**entry))
    path=HERE/'proof.npz'
    np.savez_compressed(path,**arrays)
    return dict(sha256=sha256(path.read_bytes()).hexdigest(),width=bank.width,source=bank.source,
                bound=bank.bound,accepted=bank.accepted,sectors=manifest)


def main():
    p,v,offset=inputs()
    bank=Certified(p,v)
    assert bank.accepted
    record=archive(bank)
    sec=bank.model.sectors[1]
    roots=[locate(sec,5,i,2,4,(-7.2e-5,-6.8e-5)) for i in (6,7)]
    uniform=np.linspace(-bank.width,bank.width,128)
    grid=np.unique(np.r_[uniform,roots,np.linspace(min(roots)-5e-9,max(roots)+5e-9,129)])
    samples=[]
    for t in grid:
        ref=full(p['h']+t*v,p['g'],p['e']+t*offset,p['a'],p['b'])
        error=float(abs(bank.values(t,p['e']+t*offset)-ref).max())
        assert error<bank.bound
        samples.append(dict(t=float(t),error=error))
    record.update(roots=roots,peakUniform=max(r['error'] for r in samples if r['t'] in uniform),
                  peakChecked=max(r['error'] for r in samples),samples=samples)
    (HERE/'result.json').write_text(json.dumps(record,indent=1,allow_nan=False)+'\n')
    print('bound',bank.bound,'source',bank.source['bound'],'roots',roots,
          'observed',record['peakUniform'],record['peakChecked'])


if __name__=='__main__':
    main()
