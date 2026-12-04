"""Post-lock external-support check on ALL 9- and 10-site archive entries."""
import ast
import json
import random
from benchmark import check_lock,run_case
from screen import Worker,check
from corpus import HERE,cases,features,oracle_parts,digest
import numpy as np


if __name__=='__main__':
    check_lock()
    old = cases()[0]
    discovery = {tuple(sorted(w for w,c in s['terms'].items() if c)) for s in old
                 if s['domain']=='chem' and s['split']=='discovery'}
    overlap = {s['name']:tuple(sorted(w for w,c in s['terms'].items() if c)) in discovery for s in old
               if s['domain']=='chem' and s['split']=='holdout'}
    raw = ast.literal_eval((HERE/'hamiltonians.txt').read_text())
    selected = [dict(name=name,domain='chem',split='size-extension',n=n,terms=terms,energy=e)
                for name,(_,n,terms,_,e,_) in sorted(raw.items()) if 9<=n<=10]
    assert all(not any(w.count('Y')%2 and c for w,c in s['terms'].items()) for s in selected)
    supports = [tuple(sorted(w for w,c in s['terms'].items() if c)) for s in selected]
    assert len(set(supports))==len(selected) and not discovery.intersection(supports)
    rng = random.Random(91210)
    results = []
    with Worker() as worker:
        for s in selected:
            labels,c,d = features(s,False)
            res = worker.run(s['n'],labels,c,d,[(1.,1.)],True)
            vals = res.pop('spectra')
            if vals is not None:
                a,b = oracle_parts(s)
                check(vals,np.sort(np.linalg.svd(a+b,compute_uv=False))[None,:])
            row = run_case(s,worker,rng)
            row['frozenDiag'] = dict(hit=vals is not None,terms=len(labels),**res)
            results.append(row)
            print(s['name'],row['meta'],flush=True)
    out = dict(rule='All archive entries on 9 to 10 sites; separate from primary rates.',
               lock=digest(HERE/'locked.json'),chemHoldoutSupportSeen=overlap,rows=results)
    (HERE/'extension-results.json').write_text(json.dumps(out,indent=2)+'\n')
