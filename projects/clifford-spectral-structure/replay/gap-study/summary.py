"""Rebuild paired cost summaries and the optional field-scan figure."""
import argparse
import json
from operators import HERE,np


def read(name):
    return json.loads((HERE/name).read_bytes())


def statistics(t):
    return dict(first=float(np.median(t[:,0])),later=float(np.median(t[:,-1]-t[:,0])),
                total=float(np.median(t[:,-1])),quartiles=np.quantile(t[:,-1],[.25,.75]).tolist())


def field(name):
    records=read(name)['data']['records']
    curves={}
    stats={}
    for m in sorted({r['mode'] for r in records}):
        rows=sorted((r for r in records if r['mode']==m),key=lambda r:r['rep'])
        steps=np.array([r['steps'] for r in rows])
        steps[:,0]+=[r['setup'] for r in rows]
        curves[m]=steps.cumsum(axis=1)
        stats[m]=dict(**statistics(curves[m]),error=max(r['maxError'] for r in rows))
    pairs={}
    for m,base in curves.items():
        d=curves['auto/csf']-base
        neg=np.median(d,axis=0)<0
        pairs[m]=dict(crossing=next((i+1 for i in range(len(neg)) if all(neg[i:])),None),
                      finalWins=int(sum(d[:,-1]<0)),pairQuartiles=np.quantile(d[:,-1],[.25,.5,.75]).tolist())
    return dict(stats=stats,autoVs=pairs),curves


def medians(rows):
    return {m:float(np.median([r['ms'] for r in rows if r['mode']==m])) for m in sorted({r['mode'] for r in rows})}


def draw(curves,coverage):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,(cost,span)=plt.subplots(1,2,figsize=(9,3.7),gridspec_kw={'width_ratios':[1.6,1]},layout='constrained')
    x=np.arange(1,129)
    for mode,title,color in [('auto/csf','Inferred parity + spin','#b54b35'),('whole/csf','Total spin only','#555b65'),
                             ('ao8/csf','Eight AO irreps + spin*','#007c78')]:
        lo,y,hi=np.quantile(curves[mode],[.25,.5,.75],axis=0)
        cost.fill_between(x,lo,hi,color=color,alpha=.13,lw=0)
        cost.plot(x,y,color=color,label=title)
    cost.set(xlabel='Number of distinct field values',ylabel='Cumulative time (ms)',title='N₂ at 1.20 Å · field half-width 10⁻⁴')
    cost.legend(frameon=False,fontsize=8)
    span.bar(['10⁻⁵','10⁻⁴','10⁻³','10⁻²'],[100*r['certifiedFraction'] for r in coverage],color='#507790')
    span.set(xlabel='Axial quadrupole field half-width (a.u.)',ylabel='Certified interval length (%)',ylim=(0,106),
             title='Coverage with ≤16 intervals')
    for ax in (cost,span):
        ax.spines[['right','top']].set_visible(False)
        ax.grid(axis='y',alpha=.18)
    fig.text(.015,-.05,'* All 128 full spectra checked retrospectively. The eight-irrep baseline has no interval certificate.',fontsize=8)
    fig.savefig(HERE/'field-cost.png',dpi=170,bbox_inches='tight')
    plt.close(fig)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--plot',action='store_true')
    plot=cli.parse_args().plot
    main,_=field('field-timing.json')
    domain,curves=field('domain-timing.json')
    result=dict(field=main,domain=domain,static={k:medians(v) for k,v in read('static-timing.json')['data'].items()},
                corrected={k:medians(v['timings']) for k,v in read('corrected.json').items()})
    (HERE/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    if plot:
        draw(curves,read('field-check.json')['intervals'])
