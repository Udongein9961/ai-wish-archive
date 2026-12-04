from pathlib import Path
from hashlib import sha256
from urllib.request import urlopen
import json

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'two-hole-study'
BASE='https://raw.githubusercontent.com/AsthanaLab/BenchmarkQC/7e6cc6ec9ddc87095875b10cf4f811d64de955ac/'


def sources(fetch=False):
    cat=(OLD/'catalog.json').read_bytes()
    assert sha256(cat).hexdigest()=='d8f019604fdbbe3b3bc8ca8db856105568b2591579c73b5697f88877472b0d4f'
    for r in json.loads(cat)['datasets']:
        name=r['id']
        if not name.startswith('molvqe21_') or name.startswith('molvqe21_n2_') or r['active_spatial_orbitals']>6:
            continue
        path=OLD/'inputs'/(name+'.npz')
        if not path.exists():
            path=HERE/'inputs'/(name+'.npz')
        if fetch and not path.exists():
            raw=urlopen(BASE+r['integral_data_path'],timeout=30).read()
            assert sha256(raw).hexdigest()==r['integral_sha256']
            path.parent.mkdir(exist_ok=True)
            path.write_bytes(raw)
        assert sha256(path.read_bytes()).hexdigest()==r['integral_sha256']
        yield r,path


if __name__=='__main__':
    for r,p in sources(True):
        print(p.name,flush=True)
