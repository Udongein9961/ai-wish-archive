"""Independent projection using ladder operations in the source Fock space."""
from inputs import HERE,corpus,np,verify_files
from chemistry import Determinants,terms
from scipy.sparse import coo_matrix
from collections import Counter
import gzip
import json
import re


class Restriction:
    def __init__(self,m,core,active):
        n=2*m;l=2*len(active);size=1<<l
        src=np.zeros(size,int)
        for p in core: src|=3<<(n-2*p-2)
        for i,p in enumerate(active):
            src|=((np.arange(size)>>(l-2*i-2))&3)<<(n-2*p-2)
        rank=np.full(1<<n,-1);rank[src]=np.arange(size)
        parity=np.array([(-1)**j.bit_count() for j in range(1<<n)])
        row=[];col=[];weight=[]
        for k,c,ops in terms(m):
            idx=np.arange(size);state=src.copy();sign=np.ones(size)
            for orb,create in reversed(ops):
                b=1<<(n-orb-1);keep=(state&b)==(0 if create else b)
                idx,state,sign=idx[keep],state[keep],sign[keep]
                sign*=parity[state&((1<<n)-2*b)];state^=b
            i=rank[state];ok=i>=0
            if ok.any():
                row.append(i[ok]*size+idx[ok]);col.append(np.full(sum(ok),k));weight.append(sign[ok]*c)
        self.mat=coo_matrix((np.concatenate(weight),(np.concatenate(row),np.concatenate(col))),
                            shape=(size**2,k+1)).tocsr()
        self.n=size


def main():
    verify_files();d=corpus()
    cache={};det={};summary={}
    for name,ss in d.items():
        errs=[]
        for s in ss:
            m=s['m'];key=(s['sourceM'],tuple(s['core']),tuple(s['active']))
            if key not in cache: cache[key]=Restriction(*key)
            if m not in det: det[m]=Determinants(m)
            original=(cache[key].mat@s['full']).reshape(4**m,4**m)
            err=float(np.max(abs(original-det[m].matrix(s['v']))))
            assert err<3e-11,(name,s['point'],err)
            errs.append(err)
        summary[name]=max(errs)
    out=json.loads((HERE/'results.json').read_bytes()); spin=json.loads((HERE/'dispatch-results.json').read_bytes())
    assert sum(len(v['points']) for v in out['streams'].values())==53
    assert all(t['groups']>1 for s in out['streams'].values() for t in s['frozen'])
    assert sum(t['event']=='build' for s in out['streams'].values() for t in s['frozen'][1:])==3
    for group in (out['streams'],out['controls'],spin['main']):
        for s in group.values():
            for rounds in s['times'].values(): assert np.asarray(rounds).shape==(15,len(s['points']))
    observed=Counter(t['event'] for name,s in spin['published'].items() if name!='otherChemistry' for t in s['points'])
    assert observed=={'certified':167}
    assert Counter(t['event'] for t in spin['published']['otherChemistry']['points'])=={'unsupported_odd_width':5,'fallback':5}
    assert Counter(t['event'] for t in spin['controls'])=={'certified':4,'fallback':8}
    full=json.loads((HERE/'full-results.json').read_bytes())
    assert sum(len(s['points']) for s in full['streams'].values())==28
    for s in full['streams'].values():
        n=len(s['points'])
        for method,rounds in s['times'].items():
            assert np.asarray(rounds).shape==(3,n)
            assert max(t['relative'] for t in s['events'][method])<1e-12
        for method in ('spin_dispatch','dispatch'):
            assert all(t['event']=='certified' and t['exactResidual']<=t['bound']<=1e-10 for t in s['events'][method])
    cold=json.loads((HERE/'full-cold.json').read_bytes())
    assert cold['points']==full['streams']['N2-ASF']['points']
    for rounds in cold['times'].values(): assert np.asarray(rounds).shape==(3,12)
    limits=json.loads(gzip.decompress((HERE/'limits.json.gz').read_bytes()))
    assert len(limits['excluded'])==5 and min(t['distanceLower'] for t in limits['excluded'])>.00938
    for rounds in limits['H4replay'].values(): assert np.asarray(rounds).shape==(9,656)
    report=HERE/'REPORT.md'
    if report.exists():
        for name in re.findall(r'\]\(\./([^)]+)\)',report.read_text(encoding='utf8')): assert (HERE/name).exists(),name
    (HERE/'verification.json').write_text(json.dumps(dict(maxSourceProjectionElementError=summary),indent=1)+'\n')
    print(summary)


if __name__=='__main__': main()
