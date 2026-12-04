"""Extract published Hamiltonians and independently supplied CSR matrices."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import urllib.parse
import urllib.request
import h5py
import numpy as np
from remote_h5 import RemoteFile

HERE = Path(__file__).resolve().parent
BASE = 'https://datasets.cloud.pennylane.ai/datasets/h5/'
MOLECULES = ('H2','H3+','H4')


def pack(value):
    return gzip.compress(json.dumps(value,separators=(',',':'),allow_nan=False).encode(),mtime=0)


def extract(job):
    mol,r,path = job
    cache = HERE/'frames'/f'{mol}_{r}.json.gz'
    if cache.exists():
        return
    url = BASE+urllib.parse.quote(path,safe='/')
    RemoteFile.chunk = 512*1024
    remote = RemoteFile(url)
    with h5py.File(remote,'r') as f:
        assert f['molname'].asstr()[()]==mol and float(f['bondlength'].asstr()[()])==float(r)
        assert f['basis'].asstr()[()]=='STO-3G'
        n = len(f['hf_state'])
        g = f['hamiltonian/op_0']
        words = {}
        for i,(kind,wires,c) in enumerate(zip(g['op_class_names'].asstr()[:],
                g['op_wire_labels'].asstr()[:],g['hamiltonian_coeffs'][:],strict=True)):
            letters = ['I']*n
            if kind=='Tensor':
                term = g[f'op_{i}']
                ops = zip(term['op_class_names'].asstr()[:],term['op_wire_labels'].asstr()[:],strict=True)
            else:
                ops = [(kind,wires)]
            for op,w in ops:
                if op=='Identity':
                    continue
                (wire,) = json.loads(w)
                assert op in ('PauliX','PauliY','PauliZ') and letters[wire]=='I'
                letters[wire] = op[-1]
            word = ''.join(letters)
            assert word not in words and not np.iscomplex(c) and word.count('Y')%2==0
            if c:
                words[word] = float(np.real(c))
        s = f['sparse_hamiltonian']
        values = s['data'][:]
        assert not np.any(values.imag)
        case = dict(molecule=mol,distance=float(r),n=n,terms=words,url=url,etag=remote.etag,
                    version=remote.version,shape=s['shape'][:].tolist(),
                    geometry=f['molecule/coordinates'][:].tolist(),
                    hf=f['hf_state'][:].tolist(),fci=float(f['fci_energy'][()]),
                    csr=[s['indptr'][:].tolist(),s['indices'][:].tolist(),values.real.tolist()])
    cache.with_suffix('.tmp').write_bytes(pack(case))
    cache.with_suffix('.tmp').replace(cache)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=6)
    args = p.parse_args()
    (HERE/'frames').mkdir(exist_ok=True)
    idx = HERE/'catalog.tmp'
    if idx.exists():
        tree = json.loads(idx.read_bytes())
    else:
        with urllib.request.urlopen(BASE+'foldermap.json',timeout=30) as resp:
            tree = json.load(resp)
    jobs = [(mol,key,path) for mol in MOLECULES for key,path in
            tree['qchem'][mol]['STO-3G'].items() if not key.startswith('_')]
    jobs.sort(key=lambda j:(MOLECULES.index(j[0]),float(j[1])))
    with ProcessPoolExecutor(args.workers) as pool:
        for i,_ in enumerate(pool.map(extract,jobs),1):
            if i%10==0:
                print(f'{i}/{len(jobs)}',flush=True)
    frames = [json.loads(gzip.decompress((HERE/'frames'/f'{m}_{r}.json.gz').read_bytes())) for m,r,_ in jobs]
    payload = pack(frames)
    (HERE/'scan.json.gz').write_bytes(payload)
    print(len(frames),len(payload),hashlib.sha256(payload).hexdigest(),flush=True)


if __name__=='__main__':
    main()
