"""Rebuild paired timing tables and orbital-order figure from the saved runs."""
import argparse
from pathlib import Path
import gzip
import json
import numpy as np

HERE=Path(__file__).resolve().parent


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--plot',action='store_true')
    plot=ap.parse_args().plot
    first=json.loads((HERE/'results.json').read_bytes())
    spin=json.loads((HERE/'dispatch-results.json').read_bytes())
    limits=json.loads(gzip.decompress((HERE/'limits.json.gz').read_bytes()))
    text=['# 计时明细','','时间均为毫秒。每列单独取中位数；区间为各轮全程的最小值和最大值。','']
    def table(title,streams):
        text.extend([f'## {title}','','| 数据 | 方法入口 | 首点 | 后续合计 | 全程 | 全程范围 |','|---|---|---:|---:|---:|---:|'])
        for name,methods in streams.items():
            for k,rounds in methods.items():
                t=np.array(rounds);total=t.sum(axis=1)
                text.append(f'| {name} | {k} | {np.median(t[:,0]):.3f} | {np.median(t[:,1:].sum(1)):.3f} | {np.median(total):.3f} | {min(total):.3f}–{max(total):.3f} |')
        text.append('')
    table('冻结方法、积分表达式与轨道置换对照',{n:s['times'] for n,s in {**first['streams'],**first['controls']}.items()})
    table('完整自旋多重态及积分入口',{n:s['times'] for n,s in spin['main'].items()})
    table('相同 Pauli 输入、可信来源与自动验证',limits['warm'])
    table('H₄ 回放 656 次',{'H4':limits['H4replay']})
    full=HERE/'full-results.json'
    if full.exists():
        table('原始六轨道的 4096 个奇异值',{n:s['times'] for n,s in json.loads(full.read_bytes())['streams'].items()})
    cold=HERE/'full-cold.json'
    if cold.exists():
        table('原始六轨道 N₂ 每轮现场建表',{'N2-ASF':json.loads(cold.read_bytes())['times']})
    (HERE/'tables.md').write_text('\n'.join(text)+'\n',encoding='utf-8')
    if not plot: return
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ss=first['streams']['N2-ASF']['points']
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10.6,4.0),layout='constrained')
    x=[s['point'] for s in ss]
    for lo,label,color in [(0,'Occupied','#186b83'),(3,'Virtual','#ad4e28')]:
        gaps=[]
        for s in ss:
            lab=np.array(s['labels'][lo:lo+3]);e=np.array(s['energy'][lo:lo+3])
            gaps.append(e[lab=='sigma'][0]-np.mean(e[lab=='pi']))
        ax.plot(x,gaps,'.-',label=label,color=color)
    ax.axhline(0,color='0.5',lw=.8)
    ax.axvline(1.0,color='#666666',ls='--',lw=1,label='First six-orbital rebuild')
    ax.axvline(1.2,color='#666666',ls=':',lw=1.4,label='First four-orbital rebuild')
    ax.set(xlabel='N–N distance (Å)',ylabel='σ orbital energy minus π orbital energy (Ha)',title='Orbital ordering in the six-orbital source')
    ax.legend(frameon=False,fontsize=8)
    replay=limits['H4replay'];x=np.arange(1,657)
    for name,label,color in [('frozen','Frozen compiler','#666666'),('cold_dispatch','Build decoder and spin solver now','#ad4e28'),
                             ('ready_dispatch','Decoder and spin solver ready','#186b83')]:
        t=np.cumsum(replay[name],axis=1)
        bx.plot(x,np.median(t,axis=0),label=label,color=color)
        bx.fill_between(x,t.min(0),t.max(0),color=color,alpha=.12)
    bx.set(xlabel='Full-spectrum solves (41 H₄ geometries repeated)',ylabel='Cumulative cost (ms)',title='Measured cost from Pauli input')
    bx.legend(frameon=False,fontsize=8)
    for a in (ax,bx): a.spines[['top','right']].set_visible(False)
    fig.savefig(HERE/'ordering-cost.png',dpi=165)
    plt.close(fig)


if __name__=='__main__': main()
