"""Re-extract the provider's HeH+ operators using the previous study's HDF reader."""
import gzip
import json
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'geometry-scan'))
import fetch


def use_cache(path):
    fetch.HERE = Path(path)


def main():
    catalog = HERE/'catalog.json'
    tree = json.loads(catalog.read_bytes()) if catalog.exists() else json.load(urlopen(fetch.BASE+'foldermap.json'))
    files = tree['qchem']['HeH+']['STO-3G']
    jobs = sorted([('HeH+',k,v) for k,v in files.items() if not k.startswith('_')],key=lambda x:float(x[1]))
    with tempfile.TemporaryDirectory() as path:
        directory = Path(path)/'frames'
        directory.mkdir()
        with ProcessPoolExecutor(8,initializer=use_cache,initargs=(path,)) as pool:
            for i,_ in enumerate(pool.map(fetch.extract,jobs),1):
                if i%10==0: print(i,flush=True)
        frames = [json.loads(gzip.decompress((directory/f'{m}_{r}.json.gz').read_bytes())) for m,r,_ in jobs]
    (HERE/'heh.json.gz').write_bytes(fetch.pack(frames))
    print(len(frames),'published points',flush=True)


if __name__=='__main__':
    main()
