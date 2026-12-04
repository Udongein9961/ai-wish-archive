"""Pin the complete BenchmarkQC sampling frame before filtering on public metadata."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
REV = '7e6cc6ec9ddc87095875b10cf4f811d64de955ac'
BASE = f'https://raw.githubusercontent.com/AsthanaLab/BenchmarkQC/{REV}/'
CATALOG_SHA = 'd8f019604fdbbe3b3bc8ca8db856105568b2591579c73b5697f88877472b0d4f'


def fetch(path, target, checksum=None):
    data = target.read_bytes() if target.exists() else urlopen(BASE + path, timeout=60).read()
    digest = sha256(data).hexdigest()
    if checksum and digest != checksum:
        raise ValueError(f'Checksum mismatch for {path}')
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        target.write_bytes(data)
    return digest


def eligible(row):
    m, n, s = (row[k] for k in ('active_spatial_orbitals', 'active_electrons', 'spin_2S'))
    return s > 0 and 2*m-n-s == 4


def main():
    catalog = HERE/'catalog.json'
    digest = fetch('datasets/catalog.json', catalog, CATALOG_SHA)
    rows = json.loads(catalog.read_bytes())['datasets']
    selected = [r for r in rows if eligible(r)]
    print('eligible', len(selected), 'of', len(rows), flush=True)
    def collect(row):
        dest = HERE/'inputs'/(row['id']+'.npz')
        fetch(row['integral_data_path'], dest, row['integral_sha256'])
        print(row['id'], dest.stat().st_size, flush=True)
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(collect, selected))
    (HERE/'source.json').write_text(json.dumps(dict(revision=REV,catalog_sha256=digest,
        selected=[r['id'] for r in selected]),indent=2)+'\n')


if __name__ == '__main__':
    main()
