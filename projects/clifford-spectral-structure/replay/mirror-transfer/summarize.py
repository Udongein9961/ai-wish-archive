"""Rebuild the comparison tables and optional static scientific figure from the runs."""
import json
from collections import defaultdict
from pathlib import Path
from statistics import median
import sys

HERE=Path(__file__).resolve().parent


def load(name):
    return json.loads((HERE/name).read_bytes())


def main():
    rows=load('transfer.json')
    holdout=load('holdout.json')
    frozen={(r['name'],r['scale']):r for r in load('frozen.json')}
    assert len(frozen)==len(rows)==70 and len(holdout)==16
    assert all(frozen[r['name'],r['scale']]['accepted']==r['raw']['oldAccepted'] for r in rows)
    group=defaultdict(list)
    for r in rows+holdout:
        group[r['name']].append(r)
    lines=['# 跨分子逐组比较','',
           '命中栏为冻结三次谐波法 / 新反射法。坐标轴栏只用原发布基的三个方向。','',
           '| 来源序列 | 构型数 | 原发布基 | 双轨道旋转 | 三轨道混合 | 坐标轴命中 |',
           '|---|---:|---:|---:|---:|---:|']
    for name,ss in group.items():
        cells=[f"{sum(r[k]['oldAccepted'] for r in ss)} / {sum(r[k]['accepted'] for r in ss)}" for k in ('raw','pair','mixed')]
        lines.append(f"| {name} | {len(ss)} | "+' | '.join(cells)+f" | {sum(bool(r['coordinateAxes']) for r in ss)} |")

    lines.extend(['','## 三轨道全谱计时','',
                  '单位为毫秒。每格依次给出首点、其余各点合计和全程的九轮中位数，三项各自取中位数。每轮交错四种方法。raw 是原发布基，mixed 是同一输入的三轨道混合。cold 从空缓存开始，ready 预建各自使用的项表映射。','',
                  '| 序列与输入基 | 起始条件 | 直接求谱 | 可信自旋模型 | 冻结三次谐波法 | 新反射法 |',
                  '|---|---|---:|---:|---:|---:|'])
    for name,run in load('costs.json').items():
        for label in ('cold','ready'):
            cells=[]
            for mode in ('direct','spin','auto','axes'):
                rounds=run['times'][label][mode]
                assert len(rounds)==9
                cells.append(' / '.join(f'{median(f(v) for v in rounds):.3f}' for f in
                                        (lambda v:v[0],lambda v:sum(v[1:]),sum)))
            lines.append(f'| {name} | {label} | '+' | '.join(cells)+' |')
    six=load('coupled.json')
    lab=load('lab-exact.json')
    assert len(lab)==len(six['records'])==12
    assert all(a['point']==b['point'] and a['accepted']==b['labFixedAccepted'] for a,b in zip(lab,six['records']))
    lines.extend(['','## 六轨道 N₂，36 态全谱','',
                  '每轮均从原生积分组装逐点计算，15 轮中位数，单位为毫秒。双重态配对作为已知输入。givenAngle 另给定每点的角度和通过状态。','',
                  '| 方法 | 首点 | 后续 11 点合计 | 全程 |','|---|---:|---:|---:|'])
    for mode,rounds in six['times'].items():
        lines.append('| '+mode+' | '+' | '.join(f'{median(f(v) for v in rounds):.3f}' for f in
                                                (lambda v:v[0],lambda v:sum(v[1:]),sum))+' |')
    (HERE/'tables.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    if '--plot' in sys.argv:
        from matplotlib import pyplot as plt
        fig,ax=plt.subplots(figsize=(7.4,3.8),layout='constrained')
        x=[r['point'] for r in lab]
        for items,label,marker,color in [(six['records'],'One doublet axis fixed','o','#aa462e'),
                                          (lab,'Laboratory reflection from AO labels','s','#19647e')]:
            ax.semilogy(x,[r['upper'] for r in items],marker=marker,color=color,ms=4,lw=1.4,label=label)
        ax.axhline(1e-10,color='#555555',ls='--',lw=1,label='Acceptance budget')
        ax.set(xlabel='N–N bond length (Å)',ylabel='Certified upper bound (Hartree)',
               title='N₂  ·  Six active orbitals, one α and one β electron')
        ax.grid(axis='y',alpha=.17)
        ax.spines[['top','right']].set_visible(False)
        ax.legend(frameon=False,fontsize=8,loc='center right')
        fig.savefig(HERE/'n2-reflection.png',dpi=170)
        plt.close(fig)


if __name__=='__main__': main()
