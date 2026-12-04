"""Read only selected determinant rows of independently published sparse matrices."""
from source_windows import HERE,np,STATES,select_orbitals
from remote_h5 import RemoteFile
from corpus import decompose
from chemistry import canonical_word
from urllib.parse import quote
from concurrent.futures import ProcessPoolExecutor
import gzip
import h5py
import hashlib
import json


def manifest():
    return json.loads((HERE/'pennylane-sources.json').read_bytes())


def fetch_one(job):
    name,scale,path=job
    dest=HERE/'raw'/f'PL-{name}_{scale}.json.gz'
    entry=next(e for e in manifest() if e['file']==dest.name)
    if dest.exists():
        assert hashlib.sha256(gzip.decompress(dest.read_bytes())).hexdigest()==entry['sha256']
        return
    url='https://datasets.cloud.pennylane.ai/datasets/h5/'+quote(path,safe='/')
    RemoteFile.chunk=256*1024
    assert url==entry['url']
    remote=RemoteFile(url)
    assert (remote.etag,remote.version)==(entry['etag'],entry['version'])
    with h5py.File(remote,'r') as f:
        occ=f['hf_state'][:].tolist()
        assert occ[::2]==occ[1::2] and f['molname'].asstr()[()]==name
        n=len(occ);hf=int(''.join(map(str,occ)),2)
        csr=f['sparse_hamiltonian'];ptr=csr['indptr'][:]
        assert int(csr['shape'][0])==1<<n
        def row(state):
            a,b=ptr[state:state+2]
            ix=csr['indices'][a:b];v=csr['data'][a:b]
            assert not np.any(v.imag)
            return dict(zip(map(int,ix),map(float,v.real),strict=True))
        eh=row(hf)[hf]
        eps=[]
        for i in range(n//2):
            st=hf^(1<<(n-1-2*i))
            eps.append((row(st).get(st,0.)-eh)*(1-2*occ[2*i]))
        active,chosen,gap=select_orbitals(eps,occ)
        wires=[2*i+j for i in active for j in (0,1)]
        fixed=hf&~sum(1<<(n-1-k) for k in wires)
        states=[fixed|sum(((y>>(5-i))&1)<<(n-1-k) for i,k in enumerate(wires)) for y in range(64)]
        matrix=[]
        for st in states:
            rr=row(st)
            matrix.append([rr.get(j,0.) for j in states])
        z=dict(name=name,scale=scale,url=url,etag=remote.etag,version=remote.version,states=states,
               n=n,hf=occ,energies=eps,active=active,chosen=chosen,gap=gap,geometry=f['molecule/coordinates'][:].tolist(),
               sourceSize=remote.size,matrix=matrix)
        assert np.max(abs(np.array(matrix)-np.array(matrix).T))<1e-12
    raw=json.dumps(z,separators=(',',':')).encode()
    assert hashlib.sha256(raw).hexdigest()==entry['sha256']
    packed=gzip.compress(raw,mtime=0)
    tmp=dest.with_suffix('.part');tmp.write_bytes(packed);tmp.replace(dest)
    print(name,scale,len(remote.cache),'ranges',flush=True)


def read_points():
    for entry in manifest():
        raw=gzip.decompress((HERE/'raw'/entry['file']).read_bytes())
        assert hashlib.sha256(raw).hexdigest()==entry['sha256']
        d=json.loads(raw);h=np.array(d['matrix'])
        terms={}
        for label,c in decompose((h+h.T)/2).items():
            x,z=label%64,label//64
            if not c: continue
            assert (x&z).bit_count()%2==0
            terms[canonical_word(x,z,6)]=(-1)**((x&z).bit_count()//2)*c
        from transfer_run import full_matrix
        s=dict(name='PL-'+d['name'],scale=float(d['scale']),n=6,terms=terms,active=d['active'],
               chosen=d['chosen'],gap=d['gap'],group=dict(topgroup='unreported'),rounding=0.)
        # Conversion and input Hermitization use a measured row-sum discrepancy with a rounding allowance.
        delta=np.linalg.norm(full_matrix(s)-h,np.inf)
        s['rounding']=float(delta+(8*len(terms)+64)*np.finfo(float).eps*sum(abs(c) for c in terms.values()))
        yield s,h[np.ix_(STATES,STATES)]


if __name__=='__main__':
    cat=json.loads((HERE.parent/'distorted-scan/catalog.json').read_bytes())['qchem']
    jobs=[(name,scale,cat[name]['STO-3G'][scale]) for name in ('BH3','NH3') for scale in ('0.8','1.13','1.7')]
    with ProcessPoolExecutor(6) as pool: list(pool.map(fetch_one,jobs))
