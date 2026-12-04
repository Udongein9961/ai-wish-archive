"""Paired-repetition timing statistics and event counts for the fixed holdout."""
from collections import Counter
import json
from data import HERE,np


def read(name):
    return json.loads((HERE/(name+'.json')).read_bytes())


def summarize(records):
    modes={r['mode'] for r in records}
    times={};out={}
    for method in sorted(modes):
        rs=sorted((r for r in records if r['mode']==method),key=lambda r:r['rep'])
        t=np.array([r['totalSteps'] for r in rs])
        io=np.array([r['read'] for r in rs])
        ts=t.sum(axis=1)
        times[method]=ts
        out[method]=dict(first=float(np.median(t[:,0])),remaining=float(np.median(t[:,1:].sum(axis=1))),
                         total=float(np.median(ts)),q25=float(np.quantile(ts,.25)),q75=float(np.quantile(ts,.75)),
                         compute=float(np.median((t-io).sum(axis=1))),read=float(np.median(io.sum(axis=1))),
                         err=max(r['maxError'] for r in rs))
    pairs=[]
    for left,right in [('frozen','fresh'),('frozen','labels'),('transport','frozen'),('lookup','frozen'),
                       ('frozen+swap','frozen'),('frozen+swap','labels+swap'),('labels+swap','labels'),
                       ('csrLabels+swap','csrGraph+swap'),('csrBudget+swap','csrLabels+swap'),
                       ('lookup+swap','labelsRefined+swap'),('transport+swap','lookup+swap'),
                       ('frozen+swap','csrLabels+swap')]:
        d=times[left]-times[right]
        pairs.append(dict(left=left,right=right,wins=int(sum(d<0)),trials=len(d),
                          delta=np.quantile(d,[.25,.5,.75]).tolist()))
    return dict(methods=out,pairs=pairs)


def tables(result):
    names={'pspace':'PySCF 整块入口','whole':'缓存原生内核，整块','fresh':'逐点重搜','frozen':'冻结复用器',
           'lookup':'每点积分支撑查表','transport':'尝试轨道对调再核验','labels':'积分加作者标签',
           'csrGraph':'CSR 精确连通分量','csrBudget':'CSR 预算内连通分量','csrLabels':'CSR 加作者标签',
           'labelsRefined':'作者标签，块数减少时查积分'}
    out=['# 同一全谱任务的总成本','',
         '单位为 ms。中位数按七个独立计时轮次分别计算。首点含布局构建，后八点复用同一求解器。全程含本地读取与恢复输入；计算列扣除这部分时间。','']
    for name,r in result.items():
        out.extend([f'## {name}','','| 方法 | 首点 | 后八点 | 全程 | 全程四分位区间 | 计算 |',
                    '|---|---:|---:|---:|---:|---:|'])
        for mode,s in sorted(r['costs']['methods'].items(),key=lambda kv:kv[1]['total']):
            label=names[mode.removesuffix('+swap')]+('，加自旋交换' if '+' in mode else '')
            out.append(f"| {label} | {s['first']:.3f} | {s['remaining']:.3f} | {s['total']:.3f} | {s['q25']:.3f}–{s['q75']:.3f} | {s['compute']:.3f} |")
        out.append('')
    (HERE/'tables.md').write_text('\n'.join(out),encoding='utf8')


if __name__=='__main__':
    v,o,t=read('verified'),read('orbitals'),read('timings')
    result={}
    for name,rows in v.items():
        phys=o[name];times=summarize(t[name])
        result[name]=dict(dim=rows[0]['dim'],points=len(rows),events=dict(Counter(r['event'] for r in rows)),
             transport=dict(Counter(r['transportEvent'] for r in rows)),
             maximal=sum(r['frozenMaximal'] for r in rows),transportMaximal=sum(r['transportMaximal'] for r in rows),
             sameAuthor=sum(r['authorMatches'] for r in rows),matrixRow=max(r['matrixRow'] for r in rows),
             err=max(r['layouts']['frozen']['spectrumError'] for r in rows),
             swapError=max(r['exchangeError'] for r in rows),
             sourceEnergyGap=max(abs(r['sourceRefGap']) for r in rows),
             reorders=[dict(interval=[phys[i-1]['r'],r['r']],changes=r['orderChanges'])
                       for i,r in enumerate(phys) if r['orderChanges']],
             fockIndexError=max(r['indexEnergyDiff'] for r in phys),costs=times)
    (HERE/'summary.json').write_text(json.dumps(result,indent=1)+'\n')
    tables(result)
