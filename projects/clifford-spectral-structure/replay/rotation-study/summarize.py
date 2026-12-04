"""Paired cost summaries and an optional standalone break-even plot."""
import argparse
import json
from common import HERE,np


def read(file):
    return json.loads((HERE/file).read_bytes())


def paired(aa,bb):
    diff=aa-bb
    neg=np.median(diff,axis=0)<0
    return dict(sustained=next((i+1 for i in range(len(neg)) if np.all(neg[i:])),None),
                finalWins=int(sum(diff[:,-1]<0)),finalDeltaQuartiles=np.quantile(diff[:,-1],[.25,.5,.75]).tolist())


def describe(rows,sweep=False):
    totals={};stats={}
    for mode in sorted({r['method'] for r in rows}):
        rs=sorted((r for r in rows if r['method']==mode),key=lambda r:r['rep'])
        if sweep:
            ts=np.array([r['steps'] for r in rs])
            ts[:,0]+=[r['setup'] for r in rs]
            io=np.zeros(len(rs))
        else:
            ts=np.array([r['total'] for r in rs]);io=np.array([sum(r['read']) for r in rs])
        prefix=np.cumsum(ts,axis=1);totals[mode]=prefix
        stats[mode]=dict(first=float(np.median(ts[:,0])),later=float(np.median(ts[:,1:].sum(1))),
             total=float(np.median(prefix[:,-1])),q=np.quantile(prefix[:,-1],[.25,.75]).tolist(),
             compute=float(np.median(prefix[:,-1]-io)),maxError=max(r['maxError'] for r in rs))
    return stats,totals


def plot(t,cross):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(7,4.2),layout='constrained')
    x=np.arange(1,129)
    for mode,color,label in [('whole+csf','#555b65','Total spin only'),
                             ('refined+csf','#a23b23','Inferred orbital blocks + total spin'),
                             ('lab+csf','#006c70','AO point group + total spin')]:
        y=t[mode];lo,mid,hi=np.quantile(y,[.25,.5,.75],axis=0)
        ax.fill_between(x,lo,hi,color=color,alpha=.12,linewidth=0)
        ax.plot(x,mid,color=color,label=label,linewidth=2)
    if cross is not None:
        ax.axvline(cross,color='#9b9b9b',linewidth=1,linestyle='--')
        ax.text(cross-2,ax.get_ylim()[0]+8,f'Paired break-even: {cross}',rotation=90,ha='right',fontsize=8)
    ax.set(xlabel='Number of distinct Hamiltonians solved',ylabel='Cumulative time (ms)',
           title='N₂ at 1.40 Å · affine one-body scan')
    ax.grid(axis='y',alpha=.18);ax.spines[['top','right']].set_visible(False)
    ax.legend(frameon=False,fontsize=9);fig.savefig(HERE/'break-even.png',dpi=170);plt.close(fig)


def main(draw):
    ver=read('verified.json');primary=read('timings.json');spin=read('spin-timings.json')
    summary={};lines=['# 首次与重复求解成本','','单位为 ms，七轮中位数。各列单独取中位数，四分位区间属于全程。计算列扣除读取与解压。','',
                          '方法名中的 spin 表示 α、β 字符串交换，csf 表示按全部总自旋量子数分块。','']
    for name,rs in ver.items():
        s,t=describe(primary[name]);cs,ct=describe(spin[name])
        pairs={}
        for a,b in [('align','frozen'),('one','frozen'),('refined','align'),('align+spin','upstream+spin'),
                    ('align+spin','lab+spin')]:
            if a in t and b in t:
                pairs[a+'/'+b]=paired(t[a],t[b])
        summary[name]=dict(hit={m:sum(len(r['routes'][m]['sizes'])>1 for r in rs) for m in rs[0]['routes']},
                           primary=s,totalSpinComparison=cs,pairs=pairs)
        for desc,table in [('主计时',s),('总自旋复测',cs)]:
            lines+=['## '+name+' · '+desc,'','| 方法 | 首点 | 后续合计 | 全程 | 四分位区间 | 计算 |','|---|---:|---:|---:|---:|---:|']
            for m,v in sorted(table.items(),key=lambda x:x[1]['total']):
                lines.append(f"| {m} | {v['first']:.3f} | {v['later']:.3f} | {v['total']:.3f} | {v['q'][0]:.3f}–{v['q'][1]:.3f} | {v['compute']:.3f} |")
            lines.append('')
    s,t=describe(read('sweep.json')['records'],True)
    pr={a+'/'+b:paired(t[a],t[b]) for a,b in [('refined+csf','whole+csf'),('refined+csf','lab+csf'),
                                                ('lab+csf','whole+csf'),('refined','whole')]}
    summary['sweep']=dict(methods=s,pairs=pr)
    (HERE/'summary.json').write_text(json.dumps(summary,indent=1)+'\n')
    (HERE/'tables.md').write_text('\n'.join(lines),encoding='utf8')
    if draw:
        plot(t,pr['refined+csf/whole+csf']['sustained'])


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--plot',action='store_true')
    main(cli.parse_args().plot)
