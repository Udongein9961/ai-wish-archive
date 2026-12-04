"""All non-FeS native one-hole/one-beta cases plus six-orbital sector controls."""
from pathlib import Path
from hashlib import sha256
import json
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COMMIT = '7e6cc6ec9ddc87095875b10cf4f811d64de955ac'
CATALOG = 'd8f019604fdbbe3b3bc8ca8db856105568b2591579c73b5697f88877472b0d4f'


def records(fetch=False):
    raw = (ROOT/'two-hole-study/catalog.json').read_bytes()
    assert sha256(raw).hexdigest()==CATALOG
    for row in json.loads(raw)['datasets']:
        name = row['id']
        m = row['active_spatial_orbitals']
        if name.startswith('fes_') or row['active_electrons']!=m:
            continue
        native = row['spin_2S']==m-2
        if not native and m!=6:
            continue
        candidates = [ROOT/'orbital-scan/raw/bqc'/name/'inputs/source_integrals.npz',
                      *(ROOT/folder/'inputs'/(name+'.npz') for folder in
                        ('two-hole-study','threshold-study','hole-transfer'))]
        path = next((p for p in candidates if p.is_file()),candidates[-1])
        if not path.exists() and fetch:
            url = f'https://raw.githubusercontent.com/AsthanaLab/BenchmarkQC/{COMMIT}/'+row['integral_data_path']
            data = urlopen(url,timeout=45).read()
            assert sha256(data).hexdigest()==row['integral_sha256']
            path.parent.mkdir(exist_ok=True)
            path.write_bytes(data)
        assert sha256(path.read_bytes()).hexdigest()==row['integral_sha256'],name
        yield row,path,('native' if native else 'projected')


if __name__=='__main__':
    for r,path,group in records(fetch=True):
        print(group,r['id'])
