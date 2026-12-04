"""Regenerate all timing tables and the two diagnostic plots from recorded runs."""
from pathlib import Path
from statistics import median
from fractions import Fraction
import json
import sys

HERE=Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/name).read_bytes())


def main():
    lines=['# 单线程全谱求解成本','','单位为毫秒。各列为配对交错轮次中的中位数。八个目标和十二点全序列分别从空算法缓存计时。','']
    physical=read('physical.json')['times']
    for series,run in [*read('timings.json').items(),*read('transfer-costs.json').items(),
                       *(('400 态 '+k,dict(times=v)) for k,v in physical.items())]:
        lines.extend([f'## {series}','','| 方法 | 首点 | 后续点合计 | 全程 | 全程四分位区间 |',
                      '|---|---:|---:|---:|---:|'])
        from statistics import quantiles
        for name,rounds in run['times'].items():
            totals=[sum(r) for r in rounds]
            lo,_,hi=quantiles(totals,n=4,method='inclusive')
            lines.append(f'| {name} | {median(r[0] for r in rounds):.3f} | {median(sum(r[1:]) for r in rounds):.3f} | {median(totals):.3f} | {lo:.3f}–{hi:.3f} |')
        lines.append('')
    (HERE/'tables.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    if '--plot' not in sys.argv: return
    from matplotlib import pyplot as plt
    fig,(left,right)=plt.subplots(1,2,figsize=(9.1,3.55),layout='constrained')
    records=[r for r in read('reference.json') if r['mode']=='raw' and r['point']>=1.6]
    x=[r['point'] for r in records]
    for key,label,marker,color in [('distance','One inferred plane','o','#975126'),
                                   ('alignedDistance','Member aligned to AO reference','s','#006769')]:
        left.semilogy(x,[r[key] for r in records],marker=marker,lw=1.5,ms=4,color=color,label=label)
    left.axhline(1e-6,ls='--',lw=1,color='#777777',label='Match tolerance')
    left.set(title='N₂     Laboratory-plane recovery',xlabel='N–N distance (Å)',ylabel='Projector distance')
    left.legend(frameon=True,framealpha=.96,edgecolor='none',fontsize=8,loc='upper left',bbox_to_anchor=(0,.83))
    rows=read('exclusions.json')
    y=[min(float(Fraction(*v)) for v in r['lower'].values())/1e-10 for r in rows]
    right.semilogy([r['point'] for r in rows],y,'o-',ms=4,color='#006769',lw=1.5)
    right.axhline(1,ls='--',lw=1,color='#555555',label='Exclusion threshold')
    right.set(title='FeS     All orbital reflection ranks',xlabel='Fe–S distance (Å)',ylabel='Proven lower bound / error budget')
    right.legend(frameon=False,fontsize=8,loc='lower right')
    for ax in [left,right]:
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',alpha=.15)
    fig.savefig(HERE/'plane-evidence.png',dpi=180)
    plt.close(fig)


if __name__=='__main__': main()
