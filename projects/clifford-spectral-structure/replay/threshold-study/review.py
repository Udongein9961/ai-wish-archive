"""Check rejected cuts against full spectra and reduce timing data without pooling trials."""
import json
from study import BUDGET,HERE,WIDTH,cases,matrix,np,propose


def read(name):
    return json.loads((HERE/name).read_bytes())['rows']


def times(data):
    modes=sorted({r['method'] for rows in data.values() for r in rows})
    out={}
    for m in modes:
        cols={}
        for metric in ('first','total'):
            totals=[sum(next(r[metric] for r in rows if r['method']==m and r['rep']==rep)
                        for rows in data.values()) for rep in range(5)]
            cols[metric]=float(np.median(totals))
            cols[metric+'Trials']=totals
        out[m]=cols
    return out


def main():
    frozen=read('frozen.json')
    follow=read('followup.json')
    timing=read('timing.json')
    rejected={}
    counts=dict(direct=0,covered=0,rejected=0)
    kept_by_search={}
    for name,p in cases():
        runs={r['method']:r for r in frozen[name]}
        def signature(run):
            return [(s['route'],s['calls'],s['pairs']) for s in run['sectors']]
        assert signature(runs['low'])==signature(runs['high'])
        logs=runs['high']['sectors']
        assert runs['high']['source']<BUDGET
        routes={s['route'] for s in logs}
        outcome=next(k for k in ('rejected','covered','direct') if k in routes)
        counts[outcome]+=1
        search=next(r for r in follow[name] if r['method']=='search')
        assert search['source']<BUDGET
        kept_by_search[name]=[s['sizes'] for s in search['sectors']
                              if s['route']!='rejected' and len(s['sizes'])>1]
        if outcome!='rejected':
            assert any(len(s['sizes'])>1 for s in logs)
            continue
        h,g,_,tag,mask=propose(p,'raw')
        base=matrix(p,h,g)
        slope=matrix(p,h,np.zeros_like(g))
        peak=0.
        for t in np.linspace(-WIDTH,WIDTH,129):
            m=base+t*slope
            vals=np.sort(np.concatenate([np.linalg.eigvalsh(m[np.ix_(ix,ix)]) for ix in [tag,~tag]]))
            peak=max(peak,float(abs(vals-np.linalg.eigvalsh(m)).max()))
        results=next(r for r in follow[name] if r['method']=='search')['sectors']
        rejected[name]=dict(mask=mask,observedNaiveMax=peak,
                            kept=[s['sizes'] for s in results if s['route']!='rejected' and len(s['sizes'])>1],
                            trials=[s['attempts'] for s in results])
    out=dict(frozenCounts=counts,keptBySearch=kept_by_search,
             rejected=rejected,timing=times(timing),followup=times(follow),
             maxReturnedError=max(r['error'] for data in (frozen,timing,follow) for rows in data.values() for r in rows))
    (HERE/'summary.json').write_text(json.dumps(out,indent=2)+'\n')
    print([(k,v['observedNaiveMax'],v['kept']) for k,v in rejected.items()])
    for category in ('timing','followup'):
        print(category,[(k,round(v['first'],2),round(v['total'],2)) for k,v in out[category].items()])
    print('maximum error',out['maxReturnedError'])


if __name__=='__main__':
    main()
