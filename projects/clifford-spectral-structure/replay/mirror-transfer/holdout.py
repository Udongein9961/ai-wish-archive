from source_windows import HERE,window,np,verify_lock
from transfer_run import run_set,tally
from pennylane import read_points
from axes import exact_bounds,tensor_order
from reflection import matrix
import gzip
import hashlib
import json


def extra_inputs():
    rows=json.loads((HERE/'holdout-sources.json').read_text(encoding='utf-8-sig'))
    for e in rows:
        raw=gzip.decompress((HERE/'raw'/(e['path'].split('/')[-1]+'.gz')).read_bytes())
        assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()==e['sha']
        yield window(json.loads(raw))
    yield from read_points()


if __name__=='__main__':
    verify_lock()
    assert hashlib.sha256((HERE/'axes.py').read_bytes()).hexdigest()=='3bf9661d124ad77ece1ca9822c0e437413ea8c8ffd647c0885e2cf04074dcec8'
    cases=list(extra_inputs())
    assert len(cases)==16
    rows=run_set(cases)
    for row,(case,_) in zip(rows,cases,strict=True):
        h=tensor_order(matrix(case['terms'],True))
        row['coordinateLowerBounds']=[float(exact_bounds(h,v)[0]) for v in np.eye(3)]
        row['sourceConversionAllowance']=case['rounding']
    (HERE/'holdout.json').write_text(json.dumps(rows,indent=1)+'\n')
    tally(rows)
