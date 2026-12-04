"""Run the locked endpoint on one partition; numerical thresholds never define support."""
import json
import os
import subprocess
import sys

for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np
from corpus import HERE, cases, features, oracle_parts, wave_matrix, chem_matrix, digest


class Worker:
    def __enter__(self):
        self.proc = subprocess.Popen(['node',str(HERE/'frozen-worker.mjs')],stdin=subprocess.PIPE,
                                     stdout=subprocess.PIPE,text=True,encoding='utf-8')
        self.run(1,[0],[1.],[0.],[(1.,1.)])  # both runtimes already resident
        return self

    def run(self,n,labels,a,b,gains,diagnose=False):
        req = dict(n=n,labels=labels,a=list(a),b=list(b),gains=gains,diagnose=diagnose)
        self.proc.stdin.write(json.dumps(req,separators=(',',':'),allow_nan=False)+'\n')
        self.proc.stdin.flush()
        reply = self.proc.stdout.readline()
        if not reply:
            raise RuntimeError('Frozen worker terminated')
        return json.loads(reply)

    def __exit__(self,*args):
        self.proc.stdin.close()
        self.proc.wait(timeout=15)
        self.proc.stdout.close()


def check(actual,expected):
    actual = np.asarray(actual)
    assert actual.shape == expected.shape
    err = np.max(np.abs(actual-expected)/np.maximum(1.,expected.max(axis=-1,keepdims=True)))
    assert err <= 1e-9, err
    return float(err)


def screen(split):
    all_cases, excluded = cases()
    rows = []
    with Worker() as w:
        for case in all_cases:
            if case['split'] != split:
                continue
            labels,a,b = features(case,False)
            ref_a,ref_b = oracle_parts(case)
            native = (wave_matrix if case['domain']=='wave' else chem_matrix)(case)
            np.testing.assert_allclose(native,ref_a+ref_b,atol=1e-12,rtol=1e-13)
            ref = np.sort(np.linalg.svd(ref_a+ref_b,compute_uv=False))
            out = w.run(case['n'],labels,a,b,[(1.,1.)],True)
            values = out.pop('spectra')
            err = check(values,ref[None,:]) if values is not None else None
            rows.append(dict(name=case['name'],domain=case['domain'],n=case['n'],m=len(labels),
                             hit=values is not None,error=err,**out))
    data = dict(split=split,frozenSHA=digest(HERE/'frozen-gram.mjs'),protocolSHA=digest(HERE/'protocol.md'),
                inputs={f:digest(HERE/f) for f in ['hamiltonians.txt','filters.json']},
                excluded=excluded,rows=rows)
    (HERE/f'screen-{split}.json').write_text(json.dumps(data,indent=2)+'\n')
    for r in rows:
        print(r['name'],r['m'],r['affine'],r['gram'],r['hit'])


if __name__ == '__main__':
    screen(sys.argv[1])
