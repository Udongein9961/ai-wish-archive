"""Render timing and structural tables from the measured rounds, without rerunning them."""
import json
from collections import Counter
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
NAMES = dict(whole='整矩阵对称全谱',physics='自旋占据数加数值复核',spin_parity='自旋占据数与对角奇偶对称',
             csr_guard='发布方 CSR 直接分块与复核',float_rebuild='数值连通分块每点重建',float_guard='数值旧块复核',
             float_packed='数值旧块复核与索引缓存',exact_rebuild='严格连通分块每点重建',exact_reuse='旧块严格整数复核',
             ties='有符号等值证书',ties_packed='有符号等值证书与索引缓存',projection='等幅系数投影误差界',
             forms='跨块符号和误差界',blind='直接沿用首点分块（反例对照）')


def main():
    data = json.loads((HERE/'results.json').read_text())
    lines = ['# 完整计时和结构审计','',
             '所有时间以毫秒计。首点、后续合计、全程各取九轮中位数，分别取中位数后不保证严格相加。区间为九轮全程的最小和最大值。','']
    for mol,rec in data['streams'].items():
        pts = rec['points']
        lines.extend([f'## {mol}', '',
                      '| 方法 | 首点 | 后续合计 | 全程 | 全程区间 | 最大归一化谱误差 |',
                      '|---|---:|---:|---:|---:|---:|'])
        for key,s in rec['methods'].items():
            totals = [sum(v) for v in s['roundMs']]
            lines.append(f"| {NAMES[key]} | {s['firstMs']:.3f} | {s['laterMs']:.3f} | {s['totalMs']:.3f} | {min(totals):.3f}–{max(totals):.3f} | {s['relative']:.2e} |")
        lines.extend(['', '| 距离 Å | Pauli 项 | 严格块数 | 上一最细分块失效 | 误差界法块数 | 不同符号和 / 跨块项位置 | 严格跨块最大行和 Ha | 证书上界 Ha |',
                      '|---:|---:|---:|:---:|---:|---:|---:|---:|'])
        for p in pts:
            lines.append(f"| {p['distance']:.2f} | {p['terms']} | {len(p['sizes'])} | {'是' if p['previousInvalid'] else '—'} | {p['formBlocks']} | {p['distinctForms']} / {p['cutEntries']} | {p['formRowSum']:.3e} | {p['formBound']:.3e} |")
        lines.append('')
        print(mol,len(pts),pts[0]['distance'],pts[-1]['distance'],
              {k:sum(p[k] for p in pts) for k in ('changed','previousInvalid','initialInvalid','physicalInvalid','spinParityFinest','supportChanged')})
        print('strict blocks',dict(Counter(len(p['sizes']) for p in pts)),
              'form blocks',dict(Counter(p['formBlocks'] for p in pts)))
        print('peak formBound,rowSum,spin leak',*[max(p[k] for p in pts) for k in ('formBound','formRowSum','spinParityLeak')],
              'matrix,FCI',rec['referenceMatrixError'],rec['hfSectorFCIError'])
        for key in ('exact_reuse','ties_packed','projection','forms','float_packed','spin_parity','csr_guard','blind'):
            s=rec['methods'][key]
            print(key,s['counts'],round(s['firstMs'],3),round(s['laterMs'],3),round(s['totalMs'],3),f"{s['relative']:.2e}")
        if mol=='H4':
            post=[p for p in pts if p['distance']>=0.76]
            print('suffix',len(post),Counter(p['formAction'] for p in post),
                  Counter(p['formBlocks'] for p in post),max(p['formBound'] for p in post),
                  max(p['formRowSum'] for p in post))
            for k in ('forms','float_packed','spin_parity','csr_guard'):
                t=rec['methods'][k]['roundMs']
                print('suffix_ms',k,median(sum(r[-len(post):]) for r in t))
    (HERE/'tables.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')


if __name__=='__main__':
    main()
