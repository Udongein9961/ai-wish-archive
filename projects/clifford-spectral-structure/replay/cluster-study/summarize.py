"""Summarize all global bounds and the recorded first and repeated solve costs."""
from fractions import Fraction
from pathlib import Path
from statistics import median,quantiles
import json
import sys

HERE=Path(__file__).resolve().parent


def main():
    read=lambda path:json.loads(path.read_bytes())
    results=read(HERE/'results.json')['points']
    old={r['point']:r for r in read(HERE.parent/'plane-study/exclusions.json')}
    def bound(r,tag,k):
        return float(Fraction(*r['bounds'][tag]['lower'][str(k)]))
    lines=['# 逐点误差下界与单线程成本','',
           '以下为最低跨块谱范数的保守下界，单位 Hartree。两电子列使用积分，五重态列从公开 Pauli 项重新装配。','',
           '| Fe–S (Å) | 旧秩二 | 全角覆盖秩二 | 加权见证秩二 | 五重态秩二 | 五重态所有非平凡秩中的最小下界 |',
           '|---:|---:|---:|---:|---:|---:|']
    for r in results:
        p=r['point']
        values=[float(Fraction(*old[p]['lower']['2'])),bound(r,'integrals11',2),
                bound(r,'integrals11_compact',2),bound(r,'published51',2),
                min(bound(r,'published51',k) for k in (1,2,3))]
        lines.append(f'| {p:g} | '+' | '.join(f'{v:.5e}' for v in values)+' |')
    for filename,title in [('timings.json','本地严格证明与求谱'),('pyscf-costs.json','PySCF 与同机同轮基准')]:
        for sector,arms in read(HERE/filename)['records'].items():
            lines+=['',f'## {title}，占据数 ({sector[0]}, {sector[1]})','',
                    '单位为 ms。首点包含空缓存建表，已备表列排除建表。各列独立取中位数。','',
                    '| 方法 | 轮数 | 首点 | 后续 13 点合计 | 全程 | 全程四分位区间 | 已备表全程 | 最大谱差 (Hartree) |',
                    '|---|---:|---:|---:|---:|---:|---:|---:|']
            for mode,rounds in arms.items():
                metrics=[median(f(r) for r in rounds) for f in (lambda r:r['setup']+r['steps'][0],
                         lambda r:sum(r['steps'][1:]),lambda r:r['setup']+sum(r['steps']),lambda r:sum(r['steps']))]
                lo,_,hi=quantiles([r['setup']+sum(r['steps']) for r in rounds],n=4,method='inclusive')
                lines.append(f'| {mode} | {len(rounds)} | {metrics[0]:.3f} | {metrics[1]:.3f} | {metrics[2]:.3f} | {lo:.3f}–{hi:.3f} | {metrics[3]:.3f} | {max(r["maxError"] for r in rounds):.3e} |')
    (HERE/'tables.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    if '--plot' not in sys.argv: return
    from matplotlib import pyplot as plt
    fig,ax=plt.subplots(figsize=(7.5,3.8),layout='constrained')
    x=[r['point'] for r in results]
    series=[('Previous bound, 2 electrons',[float(Fraction(*old[p]['lower']['2'])) for p in x],'o','#a46636'),
            ('Cluster bound, 2 electrons',[bound(r,'integrals11',2) for r in results],'s','#00736e'),
            ('Six-electron quintet, published Pauli terms',[bound(r,'published51',2) for r in results],'^','#42518c')]
    for label,y,marker,color in series:
        ax.semilogy(x,[v*1e10 for v in y],marker=marker,ms=4,lw=1.35,color=color,label=label)
    ax.axhline(1,ls='--',color='#686868',lw=1,label='Exclusion threshold')
    ax.set(xlabel='Fe–S distance (Å)',ylabel='Rank-two lower bound / error budget',
           title='FeS     Ruling out two odd orbital directions')
    ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.18)
    ax.legend(loc='lower right',framealpha=.96,edgecolor='none',fontsize=8)
    fig.savefig(HERE/'rank-two.png',dpi=175);plt.close(fig)


if __name__=='__main__': main()
