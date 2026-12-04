"""Fetch the hash-pinned Windows wheel used for the optional PySCF benchmark."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import gettempdir
from urllib.request import Request,urlopen
import json
import time


def main():
    name='pyscf-2.15.1-py3-none-win_amd64.whl'
    digest='2201f2f7282bfc4eba30e7159d5423ade0f5d35d73b498e83801c6efdf065183'
    dest=Path(gettempdir())/'ga-fes-baseline'/name
    dest.parent.mkdir(exist_ok=True)
    if dest.exists() and sha256(dest.read_bytes()).hexdigest()==digest:
        print(dest);return
    with urlopen('https://pypi.org/pypi/pyscf/2.15.1/json',timeout=25) as page:
        info=next(r for r in json.load(page)['urls'] if r['filename']==name)
    assert info['digests']['sha256']==digest and info['url'].startswith('https://files.pythonhosted.org/')
    block=1<<20;size=info['size']
    def chunk(start):
        end=min(start+block,size)-1
        req=Request(info['url'],headers={'Range':f'bytes={start}-{end}'})
        for attempt in range(3):
            try:
                with urlopen(req,timeout=40) as r:
                    assert r.status==206 and r.headers['Content-Range']==f'bytes {start}-{end}/{size}'
                    buf=r.read()
                assert len(buf)==end-start+1
                return buf
            except OSError:
                if attempt==2: raise
                time.sleep(attempt+1)
    with ThreadPoolExecutor(8) as pool: data=b''.join(pool.map(chunk,range(0,size,block)))
    assert len(data)==size and sha256(data).hexdigest()==digest
    tmp=dest.with_suffix('.part');tmp.write_bytes(data);tmp.replace(dest)
    print(dest)


if __name__=='__main__': main()
