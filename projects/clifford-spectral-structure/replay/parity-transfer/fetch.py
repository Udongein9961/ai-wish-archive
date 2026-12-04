"""Extract only the spin sectors and publisher metadata needed from public HDF5."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys
from urllib.parse import quote
from urllib.request import urlopen

import h5py
import numpy as np
from scipy.sparse import csr_matrix

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'geometry-scan'))
from remote_h5 import RemoteFile

BASE='https://datasets.cloud.pennylane.ai/datasets/h5/'
MOLECULES=('H2O','LiH','BeH2')


def sector(m,a,b):
    """Native alpha-major, beta-minor determinant order and phases in the source JW basis."""
    def states(k):
        return [s for s in range(1<<m) if s.bit_count()==k]
    ids=[];phases=[]
    for x in states(a):
        for y in states(b):
            det=sum(((x>>p&1)*2+(y>>p&1)) << (2*(m-1-p)) for p in range(m))
            inversions=sum((y&((1<<p)-1)).bit_count() for p in range(m) if x>>p&1)
            ids.append(det);phases.append((-1)**inversions)
    return np.array(ids),np.array(phases)


def z_masks(group,n):
    masks=[]
    for key in sorted(group,key=int):
        word=group[key]['op_0']
        assert np.array_equal(word['hamiltonian_coeffs'][:],[1])
        if word['op_class_names'].asstr()[0]=='Tensor':
            word=word['op_0']
        ops=word['op_class_names'].asstr()[:]
        wires=word['op_wire_labels'].asstr()[:]
        if any(op!='PauliZ' for op in ops):
            raise ValueError(f'Unexpected non-diagonal generator: {ops}')
        masks.append(sum(1<<(n-1-json.loads(w)[0]) for w in wires))
    return masks


def extract(job):
    mol,r,url,pinned=job
    dest=HERE/'inputs'/f'{mol}_{r}.npz'
    checkpoint=dest.with_suffix('.source.json')
    if checkpoint.exists() and dest.exists():
        entry=json.loads(checkpoint.read_bytes())
        if entry['url']==url and (not pinned or pinned==entry) and sha256(dest.read_bytes()).hexdigest()==entry['sha256']:
            return entry
    RemoteFile.chunk=512*1024
    print('reading',mol,r,flush=True)
    version=pinned.get('version') if pinned else None
    remote=RemoteFile(url+'?versionId='+quote(version,safe='') if version else url)
    if pinned and remote.etag!=pinned['etag']:
        raise ValueError('Source object changed')
    with h5py.File(remote,'r') as f:
        assert f['molname'].asstr()[()]==mol and float(f['bondlength'].asstr()[()])==float(r)
        assert f['basis'].asstr()[()]=='STO-3G'
        hf=f['hf_state'][:].astype(int)
        n=len(hf);m=n//2
        a,b=int(hf[::2].sum()),int(hf[1::2].sum())
        sg=f['sparse_hamiltonian']
        data=sg['data'][:]
        assert not np.any(data.imag)
        full=csr_matrix((data.real,sg['indices'][:],sg['indptr'][:]),shape=tuple(sg['shape'][:]))
        def block(a,b):
            ids,ph=sector(m,a,b)
            mat=full[ids][:,ids].multiply(ph[:,None]).multiply(ph).tocsr()
            mat.eliminate_zeros()
            return mat
        ref=block(a,b)
        masks=z_masks(f['symmetries'],n)
        np.savez_compressed(dest,zero=full[0,0],one=block(1,0).toarray(),other=block(0,1).toarray(),
                            opposite=block(1,1).toarray(),data=ref.data,indices=ref.indices,indptr=ref.indptr,
                            hf=hf,masks=masks,coord=f['molecule/coordinates'][:],fci=f['fci_energy'][()])
        entry=dict(molecule=mol,r=float(r),path=dest.relative_to(HERE).as_posix(),url=url,
                   etag=remote.etag,version=remote.version,sha256=sha256(dest.read_bytes()).hexdigest())
        if pinned and entry!=pinned:
            raise ValueError(f'Extract changed for {mol} {r}')
        checkpoint.write_text(json.dumps(entry))
        print(mol,r,m,a,b,len(ref.data),flush=True)
        return entry


def main():
    manifest=HERE/'sources.json'
    if manifest.exists():
        missing=[]
        for row in json.loads(manifest.read_bytes())['entries']:
            dest=HERE/row['path']
            if not dest.exists():
                missing.append((row['molecule'],dest.stem.split('_')[-1],row['url'],row))
            else:
                assert sha256(dest.read_bytes()).hexdigest()==row['sha256']
        if missing:
            with ProcessPoolExecutor(min(8,len(missing))) as pool:
                list(pool.map(extract,missing))
        print('Verified local source extracts')
        return
    with urlopen(BASE+'foldermap.json',timeout=40) as resp:
        catalog=json.load(resp)['qchem']
    jobs=[];frames={}
    for mol in MOLECULES:
        v=catalog[mol]['STO-3G']
        keys=sorted((k for k in v if not k.startswith('_')),key=float)
        frames[mol]=keys
        for i in np.rint(np.linspace(0,len(keys)-1,9)).astype(int):
            r=keys[i]
            jobs.append((mol,r,BASE+quote(v[r],safe='/'),None))
    (HERE/'inputs').mkdir(exist_ok=True)
    with ProcessPoolExecutor(8) as pool:
        entries=list(pool.map(extract,jobs))
    manifest.write_text(json.dumps(dict(catalog=BASE+'foldermap.json',frames=frames,entries=entries),indent=1)+'\n')


if __name__=='__main__':
    main()
