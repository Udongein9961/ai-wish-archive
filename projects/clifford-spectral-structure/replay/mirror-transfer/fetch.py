"""Re-fetch the pinned public JSON files and store their exact bytes compressed."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote
from urllib.request import urlopen
import gzip
import hashlib
import json
import time

HERE=Path(__file__).resolve().parent
REV='b9d6bedc99e59f3d1f930d9b9bea2848ddfc6586'
BASE=f'https://raw.githubusercontent.com/Kee-Wang/Symmer-Hamiltonian/{REV}/'


def local(entry):
    return HERE/'raw'/(Path(entry['path']).name+'.gz')


def check(data,e):
    assert len(data)==e['size'] and hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==e['sha']


def fetch(e):
    p=local(e)
    if p.exists():
        check(gzip.decompress(p.read_bytes()),e)
        return
    for i in range(3):
        try:
            with urlopen(BASE+quote(e['path'],safe='/'),timeout=90) as r: data=r.read()
            check(data,e)
            temp=p.with_suffix('.part')
            temp.write_bytes(gzip.compress(data,mtime=0))
            temp.replace(p)
            return
        except OSError:
            if i==2: raise
            time.sleep(1+i)


if __name__=='__main__':
    (HERE/'raw').mkdir(exist_ok=True)
    rows=[]
    for name in ('sources.json','holdout-sources.json'):
        rows.extend(json.loads((HERE/name).read_bytes()))
    with ThreadPoolExecutor(8) as ex: list(ex.map(fetch,rows))
    print('Verified',len(rows),'published blobs.')
