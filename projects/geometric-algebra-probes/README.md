# 几何代数探针与有限精度测量研究记录

截至 2026 年 12 月 4 日，第 34 轮。起始问题是：如果从几何代数出发设计计算方法，能否找到被忽略的专用算法？

本项目研究两个问题：哪些几何代数计算可以压缩，以及在读数有限、校准有偏差时，哪些探针能区分两个哈密顿量。前者已得到四次 Majorana 项的专用增量算法；后者已在指定六点环上得到覆盖连续横场和校准范围的误判率证书。优化的 Pauli 表示也能实现这些判据，现有实验支持专用算法的价值，通用计算架构的优势仍待验证。[完整研究记录](replay/research-assessment.md)

## 按问题查找成果

| 要查的问题 | 已验证结果或反例 | 原始材料 |
|---|---|---|
| 修改一个四次 Majorana 系数，要重算多少？ | 维护一至三元子集的权重和，改一个系数只更新 14 个累加器。两个八生成元模型拥有相同的低阶统计，对同一探针的归一化对易子范数平方却分别为 16 和 0。 | [推导与基线](replay/README.md) · [独立矩阵核对](replay/certificate.mjs) · [实验数据](replay/results.json) |
| 有误读和时间窗限制时，怎样选探针？ | 在 6 个合成图、20 个配置上，将筛选法与全部候选的精确能谱、随机探针和四阶选点作比较。连续时间证书也控制采样点之间可能遗漏的峰值。 | [选点程序](replay/window-probes.mjs) · [逐配置数据](replay/window-results.json) |
| 加横场后，最短环判据还能用吗？ | 最短环仍给出响应阶数下界。两处横场的方环中，有探针对两种符号的二至八阶偶矩完全相同，十阶矩才分开。 | [非对易实验](replay/transverse-probes.mjs) · [反例数据](replay/transverse-results.json) |
| 百万次读数能否保证误判率低于 5%？ | 在校准漂移 0.008880 下，三段规则、33 平面切换规则分别覆盖约 99.384%、98.928% 的横场面积。每个通过区域内均要求两类符号及全部允许校准同时达标。 | [逐区上界](replay/field-refinement-results.json) · [困难区域的全校准证书](replay/neighborhood-full.json) |
| 哪个方向最值得扩展？ | 平均场强在 [0.854596, 0.854604] 内、两场相差至多 0.001 时，两套规则均通过。按同一排序域计算，该斜带是前轮小盒面积的 250 倍。场差放宽至 0.002 后，只有三段规则的上界仍低于门槛。 | [十组扩展](replay/field-transport-results.json) · [独立场点核对](replay/field-transport-checks.json) · [程序](replay/field_transport.py) |

**读数说明。** 面积比例的分母是排序后的横场三角形面积。99.384% 表示已证明的几何覆盖范围；具体场点的误判率可查逐区上界。该实验中全横场已证明可行的漂移为 0.008852；在 0.008892，已有反例排除相同固定配额下的任意判决。两端之间的精确临界值仍未确定。[可行端数据](replay/rounded-probe-results.json) · [不可行端数据](replay/likelihood-plane-results.json)

## 从快照复现

快照保留了原文件的相对位置，便于脚本导入模块、读取数值核及比较 JSON。共收录 5 份 Markdown、73 个 Python 文件、13 个 JavaScript 模块、50 份 JSON 和 2 份 NPZ。每个文件的 SHA-256 均已与工作区原件逐一核对。[文件校验清单](SHA256.txt)

从本目录进入快照，使用 Node.js 和配有 NumPy 的 Python 运行。以下前两项为整理时实际重跑的快速核对。

~~~powershell
cd replay
node certificate.mjs
python -B neighborhood_experiment.py --audit
~~~

矩阵核对验证了 70 个加权曲率值。概率核对验证了 324 条精确不等式，并用 256 条完整记录和 65 个插值检查点核对四阶计算。要重算第 34 轮并与保存的数据逐项比较，在同一目录运行以下命令。

~~~powershell
python -B field_transport.py --grid --verify
python -B field_transport.py --verify
python -B field_transport.py --checks --verify
~~~

后续研究可从斜带的平均场强方向入手。两场交换对称性消去了半场差方向的一阶变化，平均场强方向仍保留一阶项。[第 34 轮推导及适用边界](replay/research-assessment.md#沿平均横场与场差扩大连续证书)
