"""Independent model/solver checks, an unseen crossing counterexample, and a post-test retry."""
import json
from model import GAP,HERE,Model,Sector,inputs,np
from coverage import Certified,sector_coverage,source_link
from pointgroup import PointGroup
from scan_geometries import quadrupole,points,ROT
from experiment import locate


def injected(model,root):
    # The added coupling is rank two, supported in one total-spin sector. It is a numerical control.
    orig=model.sectors[1]
    h=orig.h.copy()
    xs=[]
    for i,k in ((5,2),(6,4)):
        pos=np.flatnonzero(orig.labels==np.unique(orig.labels)[i])
        a,b=orig.parts[i]
        vec=np.linalg.eigh(a+root*b)[1][:,k]
        wide=np.zeros(len(h))
        wide[pos]=vec
        xs.append(wide)
    amp=7e-10*np.sign(xs[0]@(orig.h+root*orig.slope)@xs[1])
    h+=amp*(np.outer(*xs)+np.outer(*xs[::-1]))
    changed=Sector(h,orig.slope,orig.parts,orig.labels)
    def error(t):
        target=[]
        for i,sec in enumerate(model.sectors):
            h=changed.h if i==1 else sec.h
            target.extend(np.linalg.eigvalsh(h+t*sec.slope))
        return float(abs(model.values(t)-np.sort(target)).max())
    coarse=max(map(error,np.linspace(-1e-4,1e-4,128)))
    interior=error(root)
    test,_=sector_coverage(changed,1e-4,1e-9)
    assert coarse<1e-9<interior and test['route']=='rejected'
    nearby=np.linspace(root-5e-9,root+8e-9,131)
    return dict(absCoupling=abs(amp),uniformMax=coarse,atCrossing=interior,t=root,
                certificate=test['route'],calls=test['calls'],
                nearby=[dict(t=t,error=error(t)) for t in nearby])


def followup():
    p=next(x for x in points()['N2'] if x['r']==1.4)
    catalog={r['id']:r['integral_sha256'] for r in json.loads((ROT.parent/'two-hole-study/catalog.json').read_bytes())['datasets']}
    v,_=quadrupole(p,catalog)
    rows=[]
    for amplitude in (1e-13,1e-10):
        bank=Certified(p,v,amplitude=amplitude)
        rows.append(dict(amplitude=amplitude,accepted=bank.accepted,bound=bank.bound,
                         sectors=[dict(route=e['route'],calls=e['calls'],nearPairs=e['nearPairs']) for e in bank.sectors]))
    assert not rows[0]['accepted'] and rows[1]['accepted']
    return rows


def main():
    p,v,o=inputs()
    model=Model(p,v)
    baseline=PointGroup(p,v,1e-4,'ao8/csf')
    from field import generate
    regenerated,offset,_,_=generate()
    assert np.array_equal(regenerated,v) and offset==o
    _,w,native,_=source_link(model,p,v,1e-4)
    with np.load(HERE/'proof.npz',allow_pickle=False) as proof:
        assert np.array_equal(proof['w'],w)
        for k,mat in enumerate(native):
            assert np.array_equal(proof['native'+str(k)],mat)
        for k,s in enumerate(model.sectors):
            for name in ('h','slope','d','ds'):
                assert np.array_equal(proof[f's{k}_{name}'],getattr(s,name))
    # The order in which the two implementations visit spatial and spin blocks is different.
    def signatures(parts):
        return sorted((a.shape,a[np.tril_indices(len(a))].tobytes(),b[np.tril_indices(len(b))].tobytes()) for a,b in parts)
    assert signatures(baseline.fixed)==signatures([pair for sec in model.sectors for pair in sec.parts])
    sec=model.sectors[1]
    root=locate(sec,5,6,2,4,(-7.2e-5,-6.8e-5))
    control=injected(model,root)
    a=np.array([[0.]])
    toy=Sector(np.array([[0.,2e-8],[2e-8,0.]]),np.diag([1.,-1.]),
               [(a,np.array([[1.]])),(a,np.array([[-1.]]))],np.array([0,1]))
    result,_=sector_coverage(toy,1e-4,1e-9)
    assert result['route']=='rejected'
    out=dict(identicalBaselineCoefficients=True,sourceRebuilt=True,injected=control,toy=result['route'],retry=followup())
    (HERE/'checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print('counterexample',control['uniformMax'],control['atCrossing'],'post-test retry',out['retry'][1]['bound'])


if __name__=='__main__':
    main()
