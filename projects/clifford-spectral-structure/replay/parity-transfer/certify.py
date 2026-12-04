"""Exact dyadic row-sum certificates for cuts of the actual published binary64 matrix."""
from collections import defaultdict
from fractions import Fraction
import json
from scipy.sparse import tril
from data import HERE,ParityReuse,canonical,load,native_states,np


def certify(seq):
    a,b,_=native_states(seq[0]);tracker=ParityReuse(a,b)
    out=[]
    for p in seq:
        ix=tracker.step(p.h,p.g)
        label=canonical(ix,p.ref.shape[0])
        lower=tril(p.ref,k=-1,format='coo')
        cut=label[lower.row]!=label[lower.col]
        rows=defaultdict(Fraction)
        weights=abs(lower.data[cut])
        for i,j,v in zip(lower.row[cut],lower.col[cut],weights,strict=True):
            q=Fraction(float(v))
            rows[int(i)]+=q
            rows[int(j)]+=q
        bound=max(rows.values(),default=Fraction(0))
        assert bound<=Fraction(1,10**9)
        out.append(dict(r=p.r,cutLowerEntries=int(sum(cut)),maxEntry=float(max(weights,default=0.)),
                        bound=str(bound),hartree=float(bound)))
    return out


if __name__=='__main__':
    result={k:certify(v) for k,v in load().items()}
    (HERE/'certificates.json').write_text(json.dumps(result,indent=1)+'\n')
