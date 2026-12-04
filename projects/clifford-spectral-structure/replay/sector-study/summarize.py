"""Rebuild the numeric tables from experiment outputs."""
from recover import HERE,np
import json
import gzip
import hashlib
import argparse
from fractions import Fraction


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--plot',action='store_true')
    plot=ap.parse_args().plot
    def read(name): return json.loads((HERE/name).read_bytes())
    rec=read('witnesses.json')
    val=read('validation.json')
    times=read('timings.json')
    blind=read('blind-results.json')
    provenance=read('sources.json')
    assert hashlib.sha256(gzip.decompress((HERE/'parents.json.gz').read_bytes())).hexdigest()==provenance['decodedTablesSha256']
    assert hashlib.sha256((HERE.parent/'public-study/hamiltonians.txt').read_bytes()).hexdigest()==provenance['reducedSha256']
    out=['# 原始配对、模型归属与完整谱成本','','## 十个发布算子','',
         '| 算子 | 原始→低维位宽 | 配对项表差 1 范数 | 对角差下界 | 重拟合项表差 1 范数 | 最大自旋块 | 无本分子模板命中数¹ |',
         '|---|---:|---:|---:|---:|---:|---:|']
    for name,s in rec.items():
        w=s.get('witness',s.get('approximate'))
        model=val['molecules'].get(name)
        fields=[name,f"{s['n']} → {s['q']}",'—' if w is None else f"{w['residual']:.3e}",
                '—' if 'diagonalLower' not in s else f"{s['diagonalLower']:.3e}",
                '—' if model is None else f"{model['exact']:.3e}",'—' if model is None else str(model['largestBlock']),
                str(sum(r['accepted'] for r in val['transfer'][name]))]
        if w: assert float(Fraction(*w['dyadic']))==w['residual']
        out.append('| '+' | '.join(fields)+' |')
    out+=['','¹ 最后一列只拿其他分子的原始配对模板直接试用。下表的盲搜额外遍历宇称值与相位，两个实验的分母和假设不同。','',
          '## 仅使用低维项表的固定搜索','','| 算子 | 首次通过的模板 | 尝试数 | 全库合格模板数 | 冷启动 ms | 已备表 ms |',
          '|---|---|---:|---:|---:|---:|']
    for name,s in blind.items():
        out.append(f"| {name} | {s['template']} | {s['trials']} | {len(s['allFits'])} | {np.median(s['coldMs']):.3f} | {np.median(s['warmMs']):.3f} |")
    out+=['','## 全谱计时','','每列分别取中位数。单位为毫秒。dense 为稠密 Walsh 合成及厄米特对角化，frozen 为冻结分块法，trusted 为已知模型的自旋适配法，certified 逐项验收。discover 额外计入从配对文件寻找坐标的成本。','']
    for section,title in [('original','发布的低维算子，模板已备'),('scans','逐个输入不同的真实几何，模板已备'),('cold','真实几何，首点现场建表')]:
        out.extend([f'### {title}','','| 系列 | 方法 | 首点 | 后续合计 | 全程 | 全程范围 |','|---|---|---:|---:|---:|---:|'])
        for name,d in times[section].items():
            for method,ts in d.items():
                t=np.array(ts)
                assert np.all(t>0) and t.shape[0]==(5 if section=='cold' else 15)
                total=t.sum(1)
                out.append(f'| {name} | {method} | {np.median(t[:,0]):.3f} | {np.median(t[:,1:].sum(1)):.3f} | {np.median(total):.3f} | {min(total):.3f}–{max(total):.3f} |')
        out.append('')
    exp=read('prefilter-results.json')
    out.extend(['## HF、LiH、OH 三张八位表按顺序输入','','| 搜索方法 | 首轮三次合计 | 随后同序三次合计 |','|---|---:|---:|'])
    for mode in ('bank','filter','reuse','frozen','dense'):
        out.append(f"| {mode} | {np.median(np.sum(exp[mode]['cold'],1)):.3f} | {np.median(np.sum(exp[mode]['repeat'],1)):.3f} |")
    mirror=read('fast-mirror-results.json')
    out+=['','## H₃⁺ 旋转轨道后的 42 个构型','','| 映射 | 方法 | 首点 | 后续 41 点 | 全程 | 全程范围 |','|---|---|---:|---:|---:|---:|']
    for cond,d in mirror['times'].items():
        for k,rs in d.items():
            a=np.array(rs);total=a.sum(1)
            out.append(f'| {cond} | {k} | {np.median(a[:,0]):.3f} | {np.median(a[:,1:].sum(1)):.3f} | {np.median(total):.3f} | {min(total):.3f}–{max(total):.3f} |')
    (HERE/'tables.md').write_text('\n'.join(out)+'\n',encoding='utf-8')
    if plot:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        raw=val['scans']['H3+']
        x=[s['point'] for s in raw]
        fig,(ax,bx)=plt.subplots(1,2,figsize=(10.3,3.9),layout='constrained')
        ax.semilogy(x,[r['crossingLower'] for r in raw],'.-',label='Fixed orbital labels · lower bound',color='#9b4324')
        ax.semilogy(x,[r['exact'] for r in mirror['points']],'.-',label='Recovered mirror · upper bound',color='#146e78')
        ax.axhline(1e-10,color='.4',ls='--',lw=1,label='Acceptance threshold')
        ax.set(xlabel='H–H distance (Å)',ylabel='Cross-sector coupling (Ha)',title='H₃⁺  •  42 geometries')
        ax.legend(frameon=False,fontsize=8)
        names=['Direct 16-state','Known spin','Known mirror','Find and verify']
        for off,cond,label,color in [(-.18,'ready','Maps ready','#177783'),(.18,'cold','Build maps now','#be7851')]:
            totals=[np.median(np.sum(mirror['times'][cond][k],1)) for k in ('whole16','spin','known','auto')]
            rects=bx.bar(np.arange(4)+off,totals,width=.34,label=label,color=color)
            bx.bar_label(rects,fmt='%.2f',fontsize=8)
        bx.set_xticks(range(4),names,fontsize=8);bx.set(ylabel='Total for 42 inputs (ms)',title='Cost of returning all 16 singular values')
        bx.set_ylim(0,bx.get_ylim()[1]*1.10);bx.legend(frameon=False,fontsize=8)
        for panel in (ax,bx): panel.spines[['top','right']].set_visible(False)
        fig.savefig(HERE/'mirror.png',dpi=160);plt.close(fig)


if __name__=='__main__': main()
