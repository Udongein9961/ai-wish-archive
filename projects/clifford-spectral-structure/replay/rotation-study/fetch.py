"""Acquire the two pinned oxygen integral archives, or verify the saved copies offline."""
from pathlib import Path
from hashlib import sha256
import json
from urllib.request import urlopen

HERE=Path(__file__).resolve().parent
BASE='https://raw.githubusercontent.com/AsthanaLab/BenchmarkQC/7e6cc6ec9ddc87095875b10cf4f811d64de955ac/'
CATALOG=HERE.parent/'two-hole-study/catalog.json'
METADATA_HASHES={
    'o2_cas12e8o_augccpvtz_equilibrium_r1p2075':'cd5ec3257c24f69ac9d74b205945d4497af688af7c612446c1850f1e2fcd77bc',
    'o2_cas12e8o_augccpvtz_stretched_r2p0000':'880a656cc7d48152b34dc31cedeb892d4277a93a87d09386a3775f39ba37f80c',
}


def oxygen():
    raw=CATALOG.read_bytes()
    assert sha256(raw).hexdigest()=='d8f019604fdbbe3b3bc8ca8db856105568b2591579c73b5697f88877472b0d4f'
    return [r for r in json.loads(raw)['datasets'] if r['system']=='O2']


if __name__=='__main__':
    for row in oxygen():
        for extension,remote,digest in [
            ('.npz',row['integral_data_path'],row['integral_sha256']),
            ('.json',row['metadata_path'],METADATA_HASHES[row['id']]),
        ]:
            path=HERE/'inputs'/(row['id']+extension)
            data=path.read_bytes() if path.exists() else urlopen(BASE+remote,timeout=60).read()
            assert sha256(data).hexdigest()==digest,path
            if not path.exists():
                path.parent.mkdir(parents=True,exist_ok=True)
                path.write_bytes(data)
            print(path.name,len(data))
