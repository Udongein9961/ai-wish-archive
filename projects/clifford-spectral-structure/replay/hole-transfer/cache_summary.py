"""Verify the saved certificates and reproduce paired costs and the setup ablation."""
import json
from fractions import Fraction
from pathlib import Path
from statistics import median


HERE=Path(__file__).resolve().parent


def summarize(cases):
    modes=cases[0]['runs'][0].keys()
    best=[min(('fixed','local'),key=lambda m:median(r[m]['ms']['2049'] for r in c['runs'])) for c in cases]
    def totals(mode,key):
        return [sum(c['runs'][i][mode]['ms'][key] for c in cases) for i in range(5)]
    def diff(a,b):
        return [v-w for v,w in zip(a,b,strict=True)]
    end={m:totals(m,'2049') for m in modes}
    oracle=[sum(c['runs'][i][b]['ms']['2049'] for c,b in zip(cases,best,strict=True)) for i in range(5)]
    metrics={}
    for m in modes:
        metrics[m]=dict(first=median(totals(m,'1')),end=median(end[m]),
            overhead=median(diff(end[m],oracle)),winsOverPieces=sum(y<0 for y in diff(end[m],end['pieces'])),
            correct=sum(r[m]['route']==b for c,b in zip(cases,best,strict=True) for r in c['runs']))
    ablation={}
    for sub,selected in [('all',cases),('localWinners',[c for b,c in zip(best,cases,strict=True) if b=='local'])]:
        a={m:[sum(c['controlled'][i][m]['ms'] for c in selected) for i in range(7)] for m in ('none','nodes','pieces')}
        ablation[sub]={m:dict(eigh=sum(c['controlled'][0][m]['nodes'] for c in selected),
            buildMs=median(a[m]),savedMs=median(diff(a['none'],a[m]))) for m in a}
    return dict(cases=len(cases),best=best,metrics=metrics,controlledBuild=ablation,
        cachedMinusGlobal=median(diff(end['pieces'],end['none'])),
        allApprox=sum(all('direct' not in s for s in c['localProof']) for c in cases),
        worstSample=max(v['maxError'] for c in cases for r in c['runs'] for v in r.values()))


def main():
    cases=json.loads((HERE/'cache-transfer.json').read_bytes())['cases']
    assert len({(c['tag'],c['r']) for c in cases})==len(cases)==36
    for c in cases:
        proof=c['localProof']
        assert len(c['runs'])==5 and len(c['controlled'])==7
        assert proof[0]['lo']==-.001 and proof[-1]['hi']==.001
        assert all(a['hi']==b['lo'] for a,b in zip(proof,proof[1:]))
        assert Fraction(c['fixedProof']['rationalUpper'])<Fraction(1,10**9)
        for s in proof:
            assert s['hi']>s['lo'] and (s.get('direct') or Fraction(s['rationalUpper'])<Fraction(1,10**9))
        for r in c['controlled']:
            assert r['pieces']['nodes']==r['nodes']['nodes']<=r['none']['nodes']
        assert all(v['maxError']<1e-9 for r in c['runs'] for v in r.values())
    groups={k:[c for c in cases if c['tag'].startswith(k)] for k in ('N2','H6','H6center','H6shift')}
    result={k:summarize(v) for k,v in groups.items()}
    (HERE/'cache-summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
