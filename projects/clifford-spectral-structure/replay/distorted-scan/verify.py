"""Check artifacts and test the phase-class compiler on unrelated dyadic inputs."""
from common import HERE,check_lock
from fast_direct import FormBuilder,FastCut,FastBlocks,phase_basis
from scan import Layout,CutForms,BlockSpectrum,np
from experiment import load
from chemistry import canonical_word
import gzip
import hashlib
import json
import re


def main():
    check_lock()
    r=json.loads((HERE/'results.json').read_bytes())
    for f,h in r['inputs'].items(): assert hashlib.sha256((HERE/f).read_bytes()).hexdigest()==h
    assert len(load('heh.json.gz'))==42 and len(load('water.json.gz'))==78
    seed=361059
    rng=np.random.default_rng(seed)
    count=0
    for n in range(2,7):
        N=2**n
        library=[canonical_word(x,z,n) for x in range(N) for z in range(N) if (x&z).bit_count()%2==0]
        for _ in range(25):
            words=rng.choice(library,size=rng.integers(1,min(65,len(library))+1),replace=False)
            c=rng.choice([-3.,-1.,1.,3.],len(words))*2.**rng.integers(-12,4,len(words))
            case=dict(n=n,terms=dict(zip(words,c)))
            p=Layout(case)
            coeff=p.coefficients(case)
            h=p.scatter(p.synthesize(coeff))
            ids=rng.integers(0,rng.integers(1,N+1),N)
            groups=[np.flatnonzero(ids==i) for i in np.unique(ids)]
            cut=ids[:,None]!=ids
            b=FormBuilder(p)
            fast=FastCut(b,cut)
            baseline=CutForms(p,cut)
            assert fast.matrix.shape==baseline.matrix.shape
            assert np.max(np.where(cut,abs(h),0).sum(1))<=fast.bound(coeff)
            assert np.allclose(FastBlocks(b,groups).spectrum(coeff),BlockSpectrum(groups)(h),atol=1e-12,rtol=1e-12)
            for ix in b.indices:
                z=p.z[ix]
                key=np.zeros(N,int)
                for mask in phase_basis(z^z[0]): key=key*2+b.parity[p.cols&mask]
                signs=b.chi[:,z]*b.chi[:,z[:1]]
                _,label=np.unique(signs,axis=0,return_inverse=True)
                assert np.array_equal(key[:,None]==key,label[:,None]==label)
            count+=1
    for d in (r['H2O'],r['HeH+']):
        for v in d['times'].values(): assert np.asarray(v['roundMs']).shape==(9,len(d['points']))
    for v in load('crossover.json.gz')['roundMs'].values(): assert np.asarray(v).shape==(9,78*48)
    protocol=(HERE/'protocol.md').read_text(encoding='utf8')
    for filename in ('experiment.py','packed.py','bank.py'):
        assert hashlib.sha256((HERE/filename).read_bytes()).hexdigest() in protocol
    report=HERE/'REPORT.md'
    if report.exists():
        for name in re.findall(r'\]\(\./([^)]+)\)',report.read_text(encoding='utf8')):
            assert (HERE/name).is_file(),name
    print('Validated inputs and output dimensions, original and holdout locks, and',count,'random dyadic partition tests; seed',seed)


if __name__=='__main__':
    main()
