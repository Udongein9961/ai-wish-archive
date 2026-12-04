"""Run the original, SHA-pinned Gram/Walsh endpoint on each public operator."""
import gzip
import json
from pathlib import Path
from scan import Layout,reference
from screen import Worker,check
from corpus import digest,HERE as PREVIOUS

HERE = Path(__file__).resolve().parent


def main():
    frames = json.loads(gzip.decompress((HERE/'scan.json.gz').read_bytes()))
    rows = []
    with Worker() as worker:
        for s in frames:
            p = Layout(s)
            c = p.coefficients(s)
            diag = p.labels%p.size==0
            result = worker.run(p.width,p.labels.tolist(),c*diag,c*~diag,[(1.,1.)])
            spectra = result['spectra']
            error = check(spectra,reference(s)[0][None,:]) if spectra is not None else None
            rows.append(dict(molecule=s['molecule'],distance=s['distance'],hit=spectra is not None,error=error))
    result = dict(sha256=digest(PREVIOUS/'frozen-gram.mjs'),hits=sum(r['hit'] for r in rows),rows=rows)
    (HERE/'frozen-check.json').write_text(json.dumps(result,indent=1)+'\n')
    print(result['hits'],len(rows))


if __name__=='__main__':
    main()
