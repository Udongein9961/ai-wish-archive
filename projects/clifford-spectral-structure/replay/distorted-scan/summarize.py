"""Render tables from the raw timings and optionally plot the measured crossover."""
from common import HERE
import argparse
import gzip
import json
import numpy as np


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--plot',action='store_true')
    args=parser.parse_args()
    runs=[(name,json.loads((HERE/file).read_bytes())) for name,file in
          [('冻结实验与构型后缀','results.json'),('直接合成与编译对照','direct-results.json')]]
    text=['# 全部计时','', '单位毫秒。首点、后续总计、全程和范围基于九轮，各列单独求中位数。','']
    for title,data in runs:
        for mol in ('H2O','HeH+'):
            text.extend([f'## {title} · {mol}','','| 程序入口 | 首点 | 后续合计 | 全程 | 全程最小–最大 | 最大归一化谱误差 |',
                         '|---|---:|---:|---:|---:|---:|'])
            for k,stats in data[mol]['times'].items():
                a=np.array(stats['roundMs'])
                sums=a.sum(axis=1)
                text.append(f"| {k} | {np.median(a[:,0]):.3f} | {np.median(a[:,1:].sum(1)):.3f} | {np.median(sums):.3f} | {min(sums):.3f}–{max(sums):.3f} | {stats['relative']:.2e} |")
            text.append('')
    r=json.loads(gzip.decompress((HERE/'crossover.json.gz').read_bytes()))['roundMs']
    t={k:np.cumsum(vals,axis=1) for k,vals in r.items()}
    text.extend(['## 同一积分入口 · 实测累计毫秒','','| 入口 | 1 次 | 78 次 | 312 次 | 744 次 | 3744 次 |','|---|---:|---:|---:|---:|'])
    for k,st in t.items():
        text.append('| '+k+' | '+' | '.join(f'{v:.2f}' for v in np.median(st[:,[0,77,311,743,-1]],axis=0))+' |')
    (HERE/'tables.md').write_text('\n'.join(text)+'\n',encoding='utf-8')
    if args.plot:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        x=np.arange(1,1561)
        fig,ax=plt.subplots(figsize=(8,3.8),layout='constrained')
        for tag,color,label in [('cold','#17547e','Both integral maps built on first use'),
                                ('ready','#a04d22','Both integral maps already available')]:
            delta=(t['det_'+tag]-t['fast_'+tag])[:,:len(x)]
            ax.fill_between(x,delta.min(0),delta.max(0),color=color,alpha=.11)
            ax.plot(x,np.median(delta,axis=0),color=color,label=label,lw=1.8)
        gap=np.median(t['det_cold']-t['fast_cold'],axis=0)
        cross=int(np.flatnonzero(gap>=0)[-1])+2
        ax.axhline(0,color='.28',lw=.8)
        ax.axvline(cross,color='.45',ls=':',lw=1)
        ax.annotate(str(cross),(cross,0),xytext=(5,8),textcoords='offset points')
        ax.set(xlabel='Full-spectrum solves (repeated 78-geometry sequence)',
               ylabel='Determinant time minus automatic time (ms)',xlim=(1,len(x)))
        ax.spines[['top','right']].set_visible(False)
        ax.legend(frameon=False,fontsize=9)
        fig.savefig(HERE/'crossover.png',dpi=170)
        plt.close(fig)


if __name__=='__main__':
    main()
