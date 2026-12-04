"""Frozen center-basis graph screen. A hit must expose useful new bulk blocks."""
import json
from balanced_inputs import HERE,molecular
from cache_transfer import FixedPencil,SPAN,fixed_cap
from cluster_pencil import CenterPencil


def hit(native,after):
    # A new largest block at least 1/3 smaller, with >= half the spectrum in a
    # pair or more of comparable nontrivial blocks (within 25% in dimension).
    # Singletons never count towards that half.
    n=sum(native)
    if 3*max(after)>2*max(native):
        return False
    return any(len(band)>=2 and 2*sum(band)>=n
               for s in set(after) if s>=2
               for band in [[k for k in after if s<=k and 4*k<=5*s]])


def screen(cases):
    rows=[]
    for name,p,source in cases:
        base=FixedPencil(p,SPAN,direction=p['h'])
        model=CenterPencil(p,SPAN,direction=p['h'])
        raw=sorted(map(len,base.groups))
        sizes=sorted(map(len,model.groups))
        rows.append(dict(name=name,source=source,native=raw,center=sizes,hit=hit(raw,sizes),
                         nativeProof=fixed_cap(base),centerProof=fixed_cap(model)))
    return rows


if __name__=='__main__':
    rows=screen(molecular())
    (HERE/'balanced-screen.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    for r in rows:
        print(r['name'],r['native'],r['center'],r['hit'])
