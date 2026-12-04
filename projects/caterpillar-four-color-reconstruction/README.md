# 毛虫树色对称函数研究记录

日期为 2026 年 11 月 30 日。原始问题出自 Bingham、Celano、Commins、Orellana、Pan 和 Simone 的预印本 v1。这里的 $P_k$ 指普通色对称函数在 $1,q,\ldots,q^{k-1}$ 的主特化。 [原始论文](https://arxiv.org/abs/2610.31785v1)

## 复演入口

在仓库根目录用 Node.js 24 运行下列命令。第一条是交接回归，第二条完整复演六点高叶同余数分支。Lean 使用本仓库固定的 4.24.0 工具链。

```text
node caterpillars/check-six-high-handoff-regression.mjs
node caterpillars/replay-six-high-same-phases.mjs
lean --root=caterpillars caterpillars/SixSpineHighHenselArithmetic.lean
```

完整复演记录了 1,493,856 个余数代表，逐级剩余数为 `10,785 → 2,662 → 125 → 0`。各证明的精确命令、数据和 Lean 验证范围见[复核记录](caterpillars/VERIFICATION.md)。

## 最新研究成果

| 结果 | 证明范围 |
| --- | --- |
| **至多六点主干的全局重建** | [六点全局定理](caterpillars/six-spine-global.md)证明四色多项式在所有毛虫树中唯一确定每棵至多有六个非叶顶点的毛虫树。挂叶数和竞争树主干长度均无上界。 |
| 六点最后两个分支完成 | [六叶边界](caterpillars/six-spine-ninth-six-leaf-boundary.md)完成 317,091 对同键比较。[高叶同余数重建](caterpillars/six-spine-high-same-phases.md)通过精确删色根和端点收缩完成全部同余类型。 |
| 六点主干三叶分支的全局重建 | [三叶定理](caterpillars/six-spine-ninth-low-weight.md)解决最低项为 $2q^9$ 且有三叶点的全部情形。六点主干凡有一处挂叶数至多三，均已能在所有毛虫树中唯一重建。 |
| 六点主干四叶边界的全局重建 | [四叶边界定理](caterpillars/six-spine-ninth-fourth-boundary.md)覆盖最少挂叶数恰为四的全部形状。 |
| 六点主干五叶边界的全局重建 | [五叶边界定理](caterpillars/six-spine-ninth-five-leaf-endpoint.md)覆盖最少挂叶数恰为五的全部形状。结合低叶分支，六点主干凡有一处挂叶数至多五，均能在所有毛虫树中唯一重建。 |
| 全部九次首项系数二的交替和 | [交替挂叶和定理](caterpillars/six-spine-alternating-sums.md)允许任意三、四叶位置。多项式确定奇、偶位总叶数。全偶时另确定位于端点和内部的四叶加权数。 |
| 高叶六点的模十二识别 | [高叶定理](caterpillars/six-spine-high-cross-phases.md)证明两棵每处至少七叶的六点树若四色多项式相等，挂叶数逐点模十二相同或反转。 |
| 全奇六点的唯一外侧五叶点 | [外侧五叶定理](caterpillars/six-spine-odd-five-outer.md)处理唯一五叶点在端点或端邻点、其余各至少七叶的全奇树，允许任意长度的竞争者。 |
| 四叶端点与孤立最小点的新增重建 | [全偶四叶端点](caterpillars/six-spine-even-four-endpoint.md)覆盖明确的平衡及非平衡无界类。[孤立最小内点定理](caterpillars/six-spine-isolated-minimum.md)确定远离其余挂叶数的最小位置，并在所述内点类中恢复整树。 |
| 全偶平衡类跨六叶边界重建 | [六叶边界定理](caterpillars/six-spine-even-balanced-six-boundary.md)以每处至少六叶的全偶平衡树为目标，允许挂叶全偶、主干任意长的竞争树。 |
| 六点主干最低次数八的全局重建 | [八次全局定理](caterpillars/six-spine-degree-eight-global.md)完成所有首项系数和跨长度比较。六点最低次数四至八均可在所有毛虫树中唯一重建。 |
| 六点主干最低次数九的全局重建 | [九次定理](caterpillars/six-spine-degree-nine-global.md)覆盖全部首项系数及所有竞争树主干长度。 |
| 六点主干最低次数七的全局重建 | [七次全局定理](caterpillars/six-spine-degree-seven-global.md)完成全部首项系数及七至十点跨长度比较。六点主干的最低次数从四至七均可在所有毛虫树中唯一重建，挂叶数无上界。 |
| 六点主干最低次数八的全奇边界 | [一叶端点定理](caterpillars/six-spine-degree-eight-odd-endpoint.md)处理一个端点挂一片叶、其余五处挂叶数为任意至少七的奇数，允许任意六点竞争者。 |
| 六点最低次数八与十三点、十四点的分离 | [十三点比较](caterpillars/six-thirteen-degree-eight.md)和[十四点比较](caterpillars/six-spine-longer-fourteen.md)补齐最高两个待比长度。连同已有界，最低次数八的六点树可与所有十三点及更长主干区分。 |
| 六点主干最低次数四、五、六的全局重建 | [六点低次全局定理](caterpillars/six-spine-low-degrees-global.md)覆盖六点主干的三个完整最低次数，允许任意多挂叶及内部无叶，也允许竞争树的主干任意长。 |
| 六点主干与任意长主干的部分分离 | [六点跨长度定理](caterpillars/six-spine-longer-low-degrees.md)排除任意六点与十六点及更长主干的碰撞。最低次数八时已有十三点及更长的完整分离。 |
| 六点主干的高叶奇偶类 | [奇偶重建定理](caterpillars/six-spine-high-parity.md)覆盖每处至少七叶的全奇挂叶序列，允许任意六点竞争者。另有两个全偶无上界类。 |
| 至多五点主干的全局识别 | [五点主干定理](caterpillars/five-spine-global.md)覆盖所有五点主干，包括内部无叶，并允许竞争树拥有任意长的主干。结合[四点定理](caterpillars/four-spine-global.md)，普通四色主特化可唯一重建至多五个非叶顶点的毛虫树。 |
| 五点主干的最后三个最低次数 | [最低次数五](caterpillars/five-spine-degree-five-small.md)合上低系数分支，[最低次数六](caterpillars/five-spine-degree-six.md)覆盖全部形状，[最低项为 $q^7$](caterpillars/five-spine-degree-seven-unit.md)与[七次项系数至少二](caterpillars/five-spine-degree-seven-multiple.md)合上最高最低次数。 |
| 至多四点主干的全局识别 | [全局四点定理](caterpillars/four-spine-global.md)允许竞争树的主干任意长，目标树的挂叶数无上界。补齐四点对五点的全部最后缺口。 |
| 五点主干每处至少三叶的全局重建 | [三叶定理](caterpillars/five-spine-min3.md)处理所有三叶位置，并排除低叶对手与不同长度对手。竞争树的主干和挂叶数任意。 |
| 五点主干最低次数三、四的全局重建 | [最低次数三](caterpillars/five-spine-low-degree.md)覆盖两个偶位都不挂叶的类。[最低次数四](caterpillars/five-spine-low-degree-four-families.md)给出两种完整形状并分别重建。两个定理均无大小上界。 |
| 五点最低次数五的高系数分支 | [最低次数五定理](caterpillars/five-spine-low-degree-five-large.md)覆盖最低项系数至少为四的全部五点树，挂叶数无上界。 |
| 三个奇位均为两叶的全局重建 | [三叶门槛判据的推论](caterpillars/five-spine-three-leaf-recognition.md#三个奇位均挂两叶的无界类)覆盖序列 $(2,b,2,d,2)$，其中 $b,d\ge3$。 |
| 五点主干长度的全局识别 | [跨长度定理](caterpillars/five-spine-longer-comparisons.md)分离任意五点和任意更长主干，内部可不挂叶，挂叶数无上界。结合[全局四点定理](caterpillars/four-spine-global.md)，普通四色主特化可以判断主干是否恰有五点。 |
| 六点主干的无界重建 | [中央叶数差定理](caterpillars/six-spine-central-difference.md)覆盖每点至少七叶且两个中央值至多相差一叶，以及另外两类无界情形。 |
| 任意多处重复改动的留白判据 | [镜像首差与四阶矩](caterpillars/mirror-moment-margins.md)给出更短的充分留白界。只要两端留白不等，距离多重集完全相同的不同模板也可区分。 |

至多六点主干的全部类内及跨长度比较均已完成。七点及更长主干的一般四色重建仍开放。 [复核记录](caterpillars/VERIFICATION.md)

## 此前的四叶门槛与跨长度结果

| 结果 | 证明范围 |
| --- | --- |
| 五点主干的完整重建降至四叶门槛 | [四叶定理](caterpillars/five-spine-min4.md)覆盖每点至少四叶，挂叶数无上界。 [五叶定理](caterpillars/five-spine-min5.md)解决此前两种中央值的歧义，并由 Lean 检查 1,493 个仿射系统。 |
| 四点主干可与所有六点以上主干区分 | [跨长度定理](caterpillars/four-spine-longer-comparisons.md)允许内部不挂叶。当时仅余与部分五点主干的比较，后来由[四点全局定理](caterpillars/four-spine-global.md)完成。 |
| 两对不对称改动的无界重建 | [配对边判据](caterpillars/two-asymmetric-mirror-pairs.md)结合距离求值与两个单位根的前缀计数。一类新的八点无限族可唯一识别，允许任意留白及任意竞争模板。 |

此处的五点低挂叶问题后来由[五点全局定理](caterpillars/five-spine-global.md)完成。一般四色猜想与任意八处改动的无界情形仍开放。 [复核记录](caterpillars/VERIFICATION.md)

## 此前的短主干与逐位反演结果

| 结果 | 证明范围 |
| --- | --- |
| 五点主干的无界重建 | [六叶定理](caterpillars/five-spine-six-leaves.md)覆盖五处各挂至少六叶。 [五叶边界](caterpillars/five-spine-five-leaf-boundary.md)允许奇数位置同时降至五叶，也覆盖任意位置单独五叶、其余至少八叶。五处均至少五叶时，几个低次系数与方差将候选数压缩至二。 |
| 至多三点可从任意毛虫树中识别 | [短主干定理](caterpillars/short-spine-cross-length.md)允许竞争对象的主干任意长。整个至多四点的类也已重建，包括不同主干长度之间的比较。所有挂叶数无上界。 |
| 从一个距离求值反演所有相容模板 | [负三逐位反演](caterpillars/negative-three-shape-inversion.md)对给定八点距离求值，至多需精确复核 64 个模板。近镜像对称的无界类已证明唯一性，允许任意竞争模板。 |

此后的五点问题由[五点全局定理](caterpillars/five-spine-global.md)完成。一般四色猜想与任意八处改动的无界情形仍开放。[复核记录](caterpillars/VERIFICATION.md)

## 此前的四点主干与八点二阶结果

| 结果 | 证明范围 |
| --- | --- |
| 完整解决四点主干的四色重建 | [四点主干定理](caterpillars/four-spine-ordinary.md)覆盖所有四点主干毛虫树，两个内部点均可不挂叶。挂叶数无上界。 |
| 三种挂叶数的无界稀疏重建 | [带权距离定理](caterpillars/mixed-marked-palette.md)对部件取自 $\{4,5,6\}$ 或 $\{3,4,5\}$ 给出明确条件。条件施加于待重建树，候选可以有重复距离，改动点数和跨度无上界。 |
| 四次单位根二阶统计读出更多八点间隔 | [二阶统计定理](caterpillars/fourth-root-second-jet.md)在明确的留白条件下恢复无序对 $\{g_1+g_5,g_3+g_7\}$，并在两端都没有留白时给出一个模三统计。 |

一般四色猜想与八处改动的无界一般情形仍开放。[复核记录](caterpillars/VERIFICATION.md)

## 此前的重挂叶点与距离判据

| 结果 | 证明范围 |
| --- | --- |
| 任意多个大挂叶点的任意排列 | [无界重建定理](caterpillars/heavy-marked-spine.md)从普通四色主特化恢复整棵树。满足明确挂叶门槛时，允许任意多处相同改动，也覆盖多种固定、按幂次分层的大挂叶数。 |
| 四点主干的重建门槛降为每点两叶 | [四点重建定理](caterpillars/four-spine-two-leaves.md)覆盖所有四点、每点至少两叶的毛虫树。四个挂叶数可不同，也无大小上界。 |
| 从单个距离求值区分整个固定部件类的候选 | [负底数定理](caterpillars/negative-base-distance.md)允许改动点数任意。若给定树的改动点对距离互异，比较树可以有重复距离，仍能重建。固定改动数、让跨度趋于无穷时，满足这一路线的模板比例趋于 1。 |
| 八点模板的中心间隔与无界同距族 | [单位根定理](caterpillars/eight-central-gap.md)适用于奇数改动部件。加入中心间隔后，跨度至 44 的模板中原有的 144 对并列只剩 8 对。一类中心间隔也相同的无限族在任意留白下已被区分。 |

一般四色猜想仍开放。可复现程序和 Lean 形式化范围见[复核记录](caterpillars/VERIFICATION.md)。

## 此前的八点与重脊点结果

| 结果 | 证明范围 |
| --- | --- |
| 八处统一改动的四色重建 | [完整证明](caterpillars/eight-marked-caterpillars.md)覆盖改动跨度至 44。主干长度、留白、固定改动部件的大小无上界。 |
| 偶数处改动的负一二阶统计 | [新公式](caterpillars/even-marked-signed-jet.md)适用于任意部件大小且奇部件数为偶数的毛虫树。它区分两对已知的八点距离统计歧义，允许任意共同留白。 |
| 无界的八点同距族 | [双参数分离](caterpillars/eight-marked-homometric-family.md)覆盖一个拥有相同距离表与交替间距和的无穷族。四阶矩和负一二阶统计合用可区分，允许任意留白。 |
| 整数网格上的无界改动重建 | [网格定理](caterpillars/grid-marked-reconstruction.md)恢复距离多重集，并给出不等留白及足够长的等留白下的完整重建。 |
| 两个重脊点及不同外侧分支 | [内部重脊点定理](caterpillars/two-heavy-spine-markers.md)恢复不同且任意长的两外侧分支。中间至多两点时挂叶数任意，或者可有任意长的小挂叶回文序列。 |

八处改动的无界跨度一般情形仍开放。[复核记录](caterpillars/VERIFICATION.md)

## 此前的七点重建

| 结果 | 证明范围 |
| --- | --- |
| 任意七处相同改动的四色重建 | [完整证明](caterpillars/seven-marked-caterpillars.md)覆盖主干、改动跨度及挂叶数无上界的情形，允许距离重复。 |
| 一个数确定整数七点的全部距离 | [七点求值定理](caterpillars/seven-mark-energy.md)从 $\sum_d(-1/3)^d$ 恢复全部 21 个距离及重数，跨度无上界。 |
| 实直线上七点的全部同距歧义 | [分类定理](caterpillars/seven-homometry.md)给出一个双参数族和五个缩放族，包含重复距离。 |
| 四色恢复任意多个改动点的两端留白 | [留白定理](caterpillars/marked-margins.md)恢复改动区间及两端长度。一侧留白足够长时，改动点任意多也能重建。 |
| 两个重端点的毛虫树 | [双端定理](caterpillars/two-heavy-spine-ends.md)用两个重端点同时分离颜色。满足明确大小条件时，两个端点叶数和任意长的不对称内部均可恢复。 |

[奇数改动导数公式](caterpillars/odd-marked-derivative.md)和[七点无穷歧义族](caterpillars/seven-homometric-derivative.md)给出各统计量的验证及适用范围。一般四色猜想仍开放。[复核记录](caterpillars/VERIFICATION.md)

## 此前的六点距离与定根重建结果

| 结果 | 证明范围 |
| --- | --- |
| 从普通四色统计中分离端点颜色，逐点恢复任意长的主干 | [主导端点定理](caterpillars/dominant-spine-end.md)。若端点挂 $e$ 片叶、其余部分共 $n$ 个顶点，$e\ge3n+10$ 即可。其余主干点可不挂叶，位置和挂叶数没有编码要求。 |
| 四色恢复有相同分支的树 | [相同分支定理](caterpillars/dominant-identical-arms.md)。大挂叶点可移到主干内部，也可有三个及以上的相同毛虫分支。比较时分支数固定。 |
| 四点主干的完整重建降至三叶门槛 | [三叶重建](caterpillars/four-spine-three-leaves.md)用单位根、低次系数和方差恢复任意大的四个挂叶数。符号消元覆盖 283 个线性系统。 |
| 六处统一改动的位置可任意分布 | [六点重建](caterpillars/six-marked-caterpillars.md)允许点对距离重复。 |
| 直线上六点的距离表与全部同距例外 | [六点距离定理](caterpillars/six-marked-caterpillars.md#含重复距离的实数六点同距分类)从一个 $-1/3$ 幂次和恢复整数六点的整个距离多重集，并分类实数六点拥有相同距离表的所有情形。 |
| 八点出现两项统计的明确歧义 | [反例与精确复核](caterpillars/eight-marked-moment-obstruction.md)给出重复距离表不同、方差和负一求值相同的两棵树。完整四色多项式能区分。 |

一般毛虫树的四色猜想仍开放。见[复核记录](caterpillars/VERIFICATION.md)。

## 此前的短主干与无界改动结果

普通四色主特化记录各正常着色的颜色编号总和及其出现次数。以下定理在各自的类内从这份统计恢复原树。

| 结果 | 证明范围 |
| --- | --- |
| 恢复至多三个主干点的毛虫树 | [完整证明](caterpillars/three-spine-ordinary.md)覆盖所有挂叶数，也区分不同主干长度。 |
| 恢复四个主干点的毛虫树 | [完整证明](caterpillars/four-spine-reconstruction.md)要求每点至少挂四片叶，挂叶数无上界，无奇偶限制。每点至少挂三片叶时可[恢复两组交替挂叶总数](caterpillars/four-spine-cubic-min3.md)。另证交替和的[四叶门槛](caterpillars/cyclotomic-spine.md)适用于至多十二点的偶数主干。 |
| 从五处任意改动推进到无界多处改动 | [完整证明](caterpillars/one-gap-marked-caterpillars.md)覆盖至多五处任意位置的相同改动。若相邻改动间隔至多有一个例外，或所有改动点对的距离互异，则改动数也无上界。 |

一般四色猜想仍开放。可复现程序和 Lean 形式化的具体范围见[复核记录](caterpillars/VERIFICATION.md)。

## 此前的三色路径与两处改动结果

| 结果 | 范围 |
| --- | --- |
| 原始毛虫树的两处不同变化可以定位 | [四色定理](caterpillars/two-distinct-deviations.md)适用于主干通常挂三片叶、恰有两处改成给定的不同叶数。主干长度任意，无需编码增叶。 |
| 标签对和重复时仍可三色重建一类路径 | [三色定理](caterpillars/three-color-path-profiles.md)用交错前缀状态取代标签对和的唯一性。实际从两个 1,570 顶点增叶图的三色多项式恢复了底层次序。 |
| 完整三色数据继续消除路径歧义 | [最大独立集证明](caterpillars/three-color-max-sets.md)容许偶长路径的奇前缀状态重复。[镜像标签和](caterpillars/weighted-path-mirror-sums.md)可逐层恢复，即使标签本身重复。 |
| 单点着色数据的精确边界 | [多重图判据](caterpillars/weighted-path-profile-ambiguity.md)把候选路径描述成带标签的欧拉走法，并给出单点相同而完整三色统计不同的例子。 |

## 上轮挂叶编码结果

这项工作把固定色数重建用于可分叉的底层树，并给出了从一元主特化读回完整有限变量着色信息的办法。[挂叶编码重建](caterpillars/leaf-amplified-reconstruction.md)

| 结果 | 范围 |
| --- | --- |
| 统一增叶后保留完整的有限变量着色信息 | 对任意同阶图，增叶后的普通三色或四色主特化对应原图完整的三变量或四变量色对称多项式。 |
| 四色重建带标签的任意底层树 | 做过挂叶编码后，只要求底层非叶顶点有全局唯一的标签。底层叶子的标签可以重复。 |
| 三色重建带标签的二分图 | 不同顶点对的标签和互异时，可逐边恢复。也有从任意带编号图出发的多项式大小编码。 |
| 较小的充分放大界 | [分组证明](caterpillars/wronskian-slices.md)给出三色线性界及四色四次界。[局部界](caterpillars/leaf-amplification-local-bounds.md)还使用各分组的实际候选数。 |

一般毛虫树的四色重建猜想仍开放。[原猜想](https://arxiv.org/html/2610.31785v1#S6)

## 上轮单位根结果

这一轮用三次和四次单位根提取新统计量，并明确了四色主特化在代数上保留的信息。一般的四色猜想仍开放。 [原猜想](https://arxiv.org/html/2610.31785v1#S6)

| 成果 | 范围 |
| --- | --- |
| 从四色推出两色统计 | [完整证明](caterpillars/cyclotomic-spine.md)。每个主干点至少挂五片叶即可，挂叶数无上界。奇数脊长时只需四片。 |
| 从四色读出最小挂叶数 | [完整证明](caterpillars/cyclotomic-spine.md)。挂叶数同余模 6 时，还能恢复加权出现次数。 |
| 同阶图的四色主特化相等有规范代数判据 | [代数证明](caterpillars/ps4-algebra.md)。精确比较两个一元余式，并刻画每个齐次次数的像空间。 |
| 四种等距奇数挂叶数的受限重建 | [证明与计算](caterpillars/four-even-parts.md)。排除镜像位置上的两种极值配对时，长度任意。部件基准和步长为 4 的倍数时，另证脊长至 9 的所有排列。 |
| 基准为三片叶且至多四处作相同改动时可重建 | [完整证明](caterpillars/sparse-marked-moments.md)。总阶、最低次数及二阶与四阶中心矩足够。 |

## 此前推进四色猜想

原文 Conjecture 6.2 问四色着色和的完整分布能否区分所有毛虫树。已把实际穷尽验证从 30 阶推进到 **33 阶**。同时得到不受阶数上限限制的若干定理。 [运行记录](caterpillars/ps4-experiment.md)

| 成果 | 证明或证据 |
| --- | --- |
| 若脊部件取自固定的三个等差正偶数，四色统计恢复它们在脊上的任意排列 | [完整证明](caterpillars/three-even-parts.md)结合 $q=1,-1$ 的二阶信息，包含任意两种固定正偶数的[较短证明](caterpillars/two-even-parts.md)。 |
| 四色统计恢复均匀脊上的单个改变 | [证明](caterpillars/marked-part.md)用方差和导数定位。偶数基准容许任意正整数例外部件。 |
| 普通三色及更多颜色区分延长双星 | [证明](caterpillars/elongated-bistars.md)用最低次项与方差。 |
| 色数大于所有部件时，可区分一次连续区段反转带来的不同结构 | [证明](caterpillars/block-reversal.md)结合距离分解和模运算。 |
| 从方差解码一类可任意长的带标记脊 | [证明](caterpillars/ps4-variance.md)用不同指数和编码每对脊点距离。 |

一般四色猜想仍开放。现有两处二阶统计在四种等差部件的类内已有碰撞，已复核该树对的完整四色多项式不同。[方法的精确边界](caterpillars/three-even-parts.md)

## 前一轮成果

| 成果 | 验证范围 |
| --- | --- |
| 两色可区分而三色相同的无界脊长树族 | [完整证明](caterpillars/PROOF.md)。Lean 检查空中间块和同一部件重复两次时的算术端点。 |
| 两种四项中间块的充要条件 | [完整证明](caterpillars/bridge-families.md)。用独立逐顶点递推复核多项式系数。 |
| 论文列表以外的最小实例和全清单 | [精确穷举](caterpillars/ps3-results.jsonl)。最小阶为 18，该阶共有五个额外无序对。 |
| 四色区分中央反转的一类毛虫树 | [完整证明](caterpillars/ps4-separation.md)。利用随机着色和的方差及图距离。 |
| 初步有限验证 | [精确穷举](caterpillars/ps4-experiment.md)。该轮从原文报告的 25 阶扩大到 30 阶。 |

## 问题筛选与优先权

先检查了广义停车函数多面体的魔法正性。原文 Conjecture 8.1 的量词为所有维数至少三及所有正整参数。找到已经公开的 14 维反例主张和先前研究后，本轮转向色对称函数。 [原文](https://arxiv.org/html/2607.15503v1#S8) · [公开反例稿](https://aixiv.online/abs/2611.03093)

对毛虫树，进一步检索发现 TrueReturing 已公开解决 Remark 3.11 的两个原问题。其 18 阶反例已在本记录中归还原有署名。本轮工作确定了额外实例的最小阶，构造了原列表以外的无限族，随后研究仍开放的 Conjecture 6.2。基于现有公开索引与精确模式检索，所查来源未见这些扩展。发表优先权仍待独立确认。 [已有结果的原文对应](https://the-omega-institute.github.io/trureturing-mdbook/Library/Combinatorics/bingham2026principalspecializations.html) · [后续猜想](https://arxiv.org/html/2610.31785v1#S6)

## 复核

[参考仓库审查](REFERENCE.md) 固定了两个分支的精确提交，追踪了公开结果从实验、证明、验证到更正的流程。[运行记录](caterpillars/VERIFICATION.md) 汇总本地源码、执行命令、工具链与形式化边界。
