"""Regenerate the compact result tables from recorded timings."""
import json
from statistics import median
from pathlib import Path

HERE = Path(__file__).resolve().parent
def load(name):
    return json.loads((HERE/name).read_text(encoding='utf-8'))


def main():
    data = load('costs.json')
    replay = load('replay-results.json')
    screens = {s['name']:s for part in ('discovery','holdout')
               for s in load('screen-'+part+'.json')['rows']}
    rows = sorted(data['rows'],key=lambda r:(r['domain'],r['name']))
    assert len(screens)==len(rows)==len({r['name'] for r in rows})
    lines = ['# 逐例与分域计时','',
             '单位为毫秒。每格先取七轮中位数。分域总计把相同工作流的逐例中位数相加。16 次列已含第一次。','',
             '| 域 | 求解次数 | 固定领域策略 | 冻结版含回退 | 自动严格分解 | 自动含误差证书 | 实测最快领域方案之和¹ | 含已知分区的参照² |',
             '|---|---:|---:|---:|---:|---:|---:|---:|']
    for domain in ('chem','wave'):
        for cnt in ('1','16'):
            sums = [0.]*6
            for r in (r for r in rows if r['domain']==domain):
                t = r['timings'][cnt]
                ms = {k:v['medianMs'] for k,v in t.items()}
                native = [v for k,v in ms.items() if k not in ('frozen','strict','discovered','known_sectors')]
                for i,val in enumerate([ms['domain'],ms['frozen'],ms['strict'],ms['discovered'],
                                        min(native),min(native+[ms.get('known_sectors',float('inf'))])]):
                    sums[i] += val
            lines.append('| '+' | '.join([domain,cnt]+[f'{v:.3f}' for v in sums])+' |')
    lines += ['','¹ 对每个算子、每个轮数分别事后选取本机测到的最快领域实现，允许使用领域元数据。固定策略的选择规则见 locked.json。',
              '² 化学额外允许免费获得经验证的扇区编号，矩阵合成、提取各块和对角化仍计时。','',
              '| 原始算子 | 留出 | 维度 | 原始项数 | 严格分解 | 固定领域 1 / 16 | 冻结含回退 1 / 16 | 新方法含证书 1 / 16 |',
              '|---|---|---:|---:|---|---:|---:|---:|']
    for r in rows:
        m = r['meta']
        structure = '32 个二阶频率块' if m['route']=='cyclic' else '+'.join(map(str,sorted(m['strict'])))
        def both(name):
            return ' / '.join(f"{r['timings'][c][name]['medianMs']:.3f}" for c in ('1','16'))
        lines.append('| '+' | '.join([r['name'],'是' if r['split']=='holdout' else '否',
            str(2**r['n']),str(screens[r['name']]['m']),structure,both('domain'),both('frozen'),both('discovered')])+' |')
    lines += ['','## 公开原系数向量连续重放','',
              '每组输入共享非零 Pauli 标签，时间含一次建立标签布局和整个序列的求解。九轮中位数。','',
              '| 序列 | 领域浮点分块 | 冻结含回退 | 精确掩码与复核 | 加按位取反候选 | 免费提供精确分区 | 盲用初始分块的最大绝对谱误差 |',
              '|---|---:|---:|---:|---:|---:|---:|']
    for r in replay['rows']:
        t = r['methods']
        lines.append('| '+' | '.join([' → '.join(r['names'])]+[f"{t[k]['medianMs']:.3f}" for k in
                   ('native','frozen','exact','exact_flip','known')]+[f"{max(r['stalePartitionAbsErrors']):.6g}"])+' |')
    if (HERE/'extension-results.json').exists():
        lines += ['','## 锁定后的 9 至 10 位扩展组','',
                  '这些样本单列，数字均为首次 / 16 次总计，单位毫秒。','',
                  '| 算子 | 严格块大小 | 冻结含回退 | 自动严格 | 自动含证书 | 最快实测领域方案 |',
                  '|---|---|---:|---:|---:|---:|']
        for r in load('extension-results.json')['rows']:
            t = r['timings']
            def pair(k):
                return ' / '.join(f"{t[c][k]['medianMs']:.2f}" for c in ('1','16'))
            fields = [r['name'],'+'.join(map(str,sorted(r['meta']['strict']))),
                      pair('frozen'),pair('strict'),pair('discovered')]
            fields.append(' / '.join(f"{min(t[c][k]['medianMs'] for k in ('domain','dense_evd','dense_evr','native_blocks')):.2f}" for c in ('1','16')))
            lines.append('| '+' | '.join(fields)+' |')
    (HERE/'tables.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    errors = [v['error'] for r in rows for t in r['timings'].values() for v in t.values()]
    print('max normalized error',max(errors))
    for domain in ('chem','wave'):
        d=[r for r in rows if r['domain']==domain]
        print(domain,'strict wins',[(c,sum(r['timings'][c]['strict']['medianMs']<
            r['timings'][c]['domain']['medianMs'] for r in d)) for c in ('1','16')])
        print('frozen stages ms',[(c,[median(median(s[k] for s in r['timings'][c]['frozen']['stages']) for r in d)
                                      for k in ('convertMs','workerWallMs','engineMs')]) for c in ('1','16')])


if __name__=='__main__':
    main()
