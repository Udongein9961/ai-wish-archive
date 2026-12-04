"""Download only pinned public data files, verifying every Git blob identifier."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request,urlopen
import hashlib
import json
import re
import time

HERE=Path(__file__).resolve().parent
SOURCES={
 'bqc':('AsthanaLab/BenchmarkQC','7e6cc6ec9ddc87095875b10cf4f811d64de955ac'),
 'recirq':('quantumlib/ReCirq','e9f8b5aea594e4f32889696a7907bbde7bb6bf71')}


def get(url):
    for attempt in range(4):
        try:
            with urlopen(Request(url,headers={'User-Agent':'orbital-integral-benchmark'}),timeout=40) as resp:
                return resp.read()
        except OSError:
            if attempt==3: raise
            time.sleep(1+attempt)


def wanted(source,p):
    if source=='bqc':
        return re.fullmatch(r'datasets/benchmarkQC/systems/(c2h4_cas2e2o_.*|ch2_cas6e6o_.*|n2_sto6g_cas4e4o_historical_.*|n2_ccpvdz_cas6e6o_fixed_size_asf_.*|fes_anorccmb_cas6e6o_.*)/(inputs/source_integrals.npz|metadata.json|hamiltonian.npz)',p)
    return re.fullmatch(r'recirq/hfvqe/molecular_data/hydrogen_chains/h_(6|8)_sto-3g/bond_distance_[^/]+/([^/]+\.hdf5|h_core.npy|tei.npy|overlap.npy|true_opdm.npy)',p)


def main():
    files=[]
    for source,(repo,commit) in SOURCES.items():
        tree=json.loads(get(f'https://api.github.com/repos/{repo}/git/trees/{commit}?recursive=1'))
        assert not tree['truncated'] and tree['sha']==commit
        for e in tree['tree']:
            p=e['path']
            if e['type']=='blob' and wanted(source,p):
                clean='/'.join(p.split('/')[3:]) if source=='bqc' else '/'.join(p.split('/')[4:])
                files.append(dict(source=source,path='raw/'+source+'/'+clean,blob=e['sha'],
                    url=f'https://raw.githubusercontent.com/{repo}/{commit}/{p}'))
    def download(e):
        f=HERE/e['path']
        data=f.read_bytes() if f.exists() else get(e['url'])
        assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==e['blob']
        f.parent.mkdir(parents=True,exist_ok=True)
        if not f.exists(): f.write_bytes(data)
        e['sha256']=hashlib.sha256(data).hexdigest()
    with ThreadPoolExecutor(10) as pool:
        list(pool.map(download,files))
    (HERE/'sources.json').write_text(json.dumps(files,indent=1)+'\n')
    print(len(files),'verified source blobs')


if __name__=='__main__': main()
