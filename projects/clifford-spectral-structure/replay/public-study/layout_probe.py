"""Post hoc paired control: fixed row permutation, unchanged singular values."""
import json
from screen import Worker,check
import numpy as np
from corpus import HERE,cases,decompose,wave_matrix,oracle_parts


def main():
    rows = []
    with Worker() as worker:
        for s in cases()[0]:
            if s['domain']!='wave':
                continue
            a = wave_matrix(s)
            interleaved = a.reshape(2,len(a)//2,len(a)).transpose(1,0,2).reshape(a.shape)
            c = decompose(interleaved)
            result = worker.run(s['n'],list(c),list(c.values()),[0.]*len(c),[(1.,1.)],True)
            values = result.pop('spectra')
            p,q = oracle_parts(s)
            ref = np.sort(np.linalg.svd(p+q,compute_uv=False))
            err = check(values,ref[None,:]) if values is not None else None
            rows.append(dict(name=s['name'],terms=len(c),hit=values is not None,error=err,**result))
    (HERE/'layout-results.json').write_text(json.dumps(rows,indent=2)+'\n')
    print([(r['name'],r['terms'],r['hit']) for r in rows])


if __name__=='__main__':
    main()
