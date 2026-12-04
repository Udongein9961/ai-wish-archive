"""Use the publisher's actual generators, X pivots and sector, without fitting them."""
from recover import HERE, np, masks, map_terms, exact_difference
from model import SectorModel,states_for,taper
from study import reference,verified
from chemistry import JordanWigner
from itertools import product
import json


def witness(generators,pivot_wires,signs):
    n=len(generators[0])
    zs=[masks(s)[1] for s in generators]
    assert all(masks(s)[0]==0 for s in generators)
    pivots=[n-1-i for i in pivot_wires]
    assert len(set(pivots))==len(pivots)==len(signs)==len(zs)
    assert all(((z>>p)&1)==(i==j) for i,z in enumerate(zs) for j,p in enumerate(pivots))
    sites=[j for j in range(n) if j not in pivots]
    origin=sum((sig<0)<<p for sig,p in zip(signs,pivots))
    columns=[(1<<j)|sum(((z>>j)&1)<<p for z,p in zip(zs,pivots)) for j in sites]
    # For each U=(X_p+Z_g)/sqrt(2), contraction with the chosen X eigenstate
    # contributes its sign raised to the removed occupation bit, up to a global phase.
    phase=sum(((col&origin).bit_count()%2)<<j for j,col in enumerate(columns))
    return dict(origin=origin,columns=columns,sites=sites,phase=phase)


def run():
    data=json.loads((HERE/'published-heh.json').read_bytes())
    parent,target=data['parent'],data['target']
    all_spectra=[];record={};jw=JordanWigner(2)
    for signs in product([1,-1],repeat=2):
        w=witness(data['generators'],data['pivotWires'],signs)
        ts=taper(parent,w)
        ref=reference(ts)
        all_spectra.extend(ref)
        distance=float(exact_difference(map_terms(parent,states_for(w),w['sites']),parent,target,w['phase']))
        record[str(signs)]=dict(witness=w,originalToPublishedDistance=distance)
        if list(signs)==data['sector']:
            assert distance<1e-10
            row=verified(SectorModel(jw,w),target,reference(target))
            assert row['accepted']
            record[str(signs)].update(row)
        else: assert distance>1e-4
    err=float(max(abs(np.sort(all_spectra)-reference(parent))))
    assert err<1e-12
    result=dict(sectors=record,allSectorsSpectralError=err)
    (HERE/'metadata-result.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)


if __name__=='__main__': run()
