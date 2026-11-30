# 复现记录

本地执行日期为 2026 年 11 月 29 日至 30 日。脚本使用 Node.js v24.19.0。以下命令均从工作区根目录执行。输出文件记录每阶的计数、候选和结果。

| 命令 | 本地结果 |
| --- | --- |
| `node caterpillars/search.mjs 4 26` | [主枚举输出](ps3-results.jsonl)。最小额外对在 18 阶，该阶共有五个。 |
| `node caterpillars/verify-ps3-minimum.cjs 22` | [独立枚举输出](ps3-independent-results.jsonl)。阶 4 至 22 的见证配对与主枚举一致。 |
| `node caterpillars/check-bridge-families.mjs` | 逐顶点系数递推验证了 612 组正例及 288 组分类正反例。 |
| `node caterpillars/verify-ps4.cjs`，显式传入阶数 4 至 33 | [四色全量输出](ps4-results.jsonl)。1,073,807,357 个同构类中无相同多项式的同阶异类。33 阶的 112 个模碰撞桶共 224 个候选，全部用多项式系数编码复核。[命令和内存用量](ps4-experiment.md) |
| `node caterpillars/verify-three-even-parts.mjs` | 三组偶数等差部件集合的 9,837 个部件序列，19,296 次精确导数比较，并重现四部件方法边界。 |
| `node caterpillars/check-two-even-parts.mjs` | 四组偶数部件集合的 8,184 个序列及两个二阶恒等式。 |
| `node caterpillars/check-marked-part.mjs` | 3,344 组逐顶点计算，检查导数及模 3 定位。 |
| `node caterpillars/check-ps4-variance.mjs` | 3,264 组方差、816 组四阶矩与 70 组距离解码。 |
| `node caterpillars/verify-elongated-bistars.mjs` | 6,853 个延长双星，配合三至八种颜色共 41,118 次精确检查。 |
| `node caterpillars/check-ps4-structural.mjs` | 4,614 次单位根取值、5,460 次三次单位根展开、6,660 个四叶边界偶长实例，以及 2,544 个重复标记实例。四叶实例含 1,975 个有四叶点的同相位实例。 |
| `node caterpillars/check-cyclotomic-minimum.mjs` | 354 组精确分圆整除和最小挂叶数恢复。 |
| `node caterpillars/check-ps4-algebra.mjs` | 1,292 个对称基单项式，核对 0 至 24 次的展开与秩。 |
| `node caterpillars/verify-four-even-parts.mjs` | 核对 437 对二阶统计相同的树及其第三阶导数，并验证具体方法边界。 |
| `node caterpillars/verify-four-even-symbolic.mjs` | 175,614 个反转代表及 8,677 对二阶并列，精确验证脊长至 9 的符号参数定理。 |
| `node caterpillars/verify-leaf-amplified.mjs` | 1,442 棵底层树、512 个二分图、256 个三可着色图，18 次逐系数交叉检查，另从两个 243 阶多项式反解底层图。 |
| `node caterpillars/check-leaf-amplification-bounds.mjs` | 十组参数的 598 列，模素数求值矩阵均有满秩子式。 |
| `node caterpillars/verify-three-color-paths.mjs` | 重建 775 条满足前缀条件的路径，另由两个 1,570 阶三色多项式反解有重合标签对和的底层路径。 |
| `node caterpillars/verify-three-color-max-sets.mjs` | 从完整三色数据重建 11,837 条满足偶前缀条件的路径，含 3,140 条存在奇前缀状态重复的路径。 |
| `node caterpillars/verify-weighted-path-profiles.mjs` | 比较至多九个顶点、固定连续标签的三色分组数据，重放精确单点碰撞例子，并从导数恢复 3,279 个序列的镜像和。 |
| `node caterpillars/check-two-deviations.mjs` | 4,620 棵未编码毛虫树、3,360 次同间距的位置比较及 5,440 个整数行列式。 |
| `node caterpillars/check-three-spine-ordinary.mjs` | 阶数 1 至 48 的 8,420 棵短主干毛虫树，含 5,950 次三次单位根展开。 |
| `node caterpillars/check-four-spine.mjs` | 20,736 个四点挂叶序列、561 次同端点和的等方差比较、20 次端点和不同的等方差比较及 3,136 个四叶边界代换。另用 64 对树复核最难分辨的单位根边界。 |
| `node caterpillars/check-four-spine-cubic-min3.mjs` | 4,096 个三叶边界的四点主干，含 686 个同相位四阶修正。在 $\mathbb Z[\omega]$ 中精确计算。 |
| `node caterpillars/verify-one-gap-marked.mjs` | 791,180 个五点相对模板、33,876 个等间隔或单例外间隔模板。另有 120 个完整四色实例和 12 个精确仿射排序区间。 |
| `node caterpillars/check-four-spine-min3.mjs` | 精确分类 283 个参数无上界的线性系统，另枚举 615,195 个三叶边界反转代表，复核 151 次方差并列的九阶分离。 |
| `node caterpillars/check-dominant-spine-end.mjs` | 3,124 次定根解码，1,023 个同阶且主导端叶数未固定的四色实例，24 次有限域满秩复核。另直接从单个四色多项式完整反解 3 棵树。 |
| `node caterpillars/check-dominant-identical-arms.mjs` | 397 个同为 84 阶的三色或四色分支实例，含 342 次用主干递推的逐系数交叉核查。 |
| `node caterpillars/verify-six-mark-cross-branch.mjs` | 四色六点重建使用 234 个符号状态。单求值确定距离多重集使用独立的 164,706 个符号状态。另比较 612,535 个跨度至 45 的六点模板及 6 个完整四色实例。 |
| `node caterpillars/check-marked-distance-boundary.mjs` | 检查跨度至 39 的 1,631,796 个七点反转代表、跨度至 13 的 883 个八点反转代表和 3 组完整四色多项式。八点的不同距离表首次在跨度 13 得到相同求值。 |
| `node caterpillars/check-seven-marked.mjs` | 7,946,500 个跨度至 50 的反转代表。逐顶点核对 832 次负一导数，排除 184 对方差并列模板中的全部 242 对导数并列。留白和挂叶数没有上界。 |
| `node caterpillars/check-seven-paired-margins.mjs` | 十个参数仿射区间、三个孤立非退化分界值，及等留白与单单位留白的符号判别。 |
| `node caterpillars/verify-seven-mark-energy.mjs` | 5,017,305 个精确仿射状态覆盖任意七点的跨度，1,220 个终止状态均给出真正同距的模板。 |
| `node caterpillars/verify-seven-homometry.mjs` | 从头重放距离核验，再将非全等模板归为一个双参数族与五个缩放族，复核五个缩放族的导数分离。 |
| `node caterpillars/check-marked-margins.mjs` | 144 次完整四色多项式的四阶矩恒等式与 20 对同距模板的内部高次数抵消。 |
| `node caterpillars/check-seven-homometric-derivative.mjs` | 2,228 次负一导数逐顶点复核，25 对完整四色实例，及 472 个跨度至 12 的七点反转代表。 |
| `node caterpillars/check-two-heavy-spine-ends.mjs` | 3,584 个同为 14,002 阶的多项式指纹、511 个精确定色矩阵、12 组有限域线性秩。 |
| `node caterpillars/check-eight-marked.mjs` | 19,167,599 个跨度至 44 的八点模板。144 对方差和负一求值并列，28,604 次有限框中的整系数比较排除全部四阶并列。 |
| `node caterpillars/check-even-mark-signed-jet.mjs` | 560 个四色多项式的负一中心化二阶统计、4 行八点比较式及 864 次留白和部件值代换。 |
| `node caterpillars/check-grid-marked-reconstruction.mjs` | 25 对同距网格模板的边界判据，含多达 80 个改动点，另比较 12 个实际四色多项式。 |
| `node caterpillars/check-eight-homometric-family.mjs` | 5 项符号恒等式、340 次四色比较、102 次前缀合并和 92 次四阶矩核对。 |
| `node caterpillars/check-two-heavy-spine-markers.mjs` | 2,048 个定根分支向量、2,382 个精确交比、1,296 个双点有序挂叶数组合，及同阶 5,405 棵树的完整四色指纹。 |
| `node caterpillars/check-heavy-marked-spine.mjs` | 239 次混合矩位置复核。从 166、192、572 顶点的三个完整四色多项式反解标记排列，最后一例包含两种不同的大挂叶数。 |
| `node caterpillars/check-four-spine-min2.mjs` | 729 次三次单位根与低次系数核对，25,991 个挂叶数至 25 的反转代表，另核对证明归约得到的全部 201 个有限比较。 |
| `node caterpillars/check-negative-base-distance.mjs` | 30,030 次负底数规范化、29,828 次逆变换、252 次方差与 189 次四阶放置公式核对。 |
| `node caterpillars/check-eight-central-gap.mjs` | 48 次实际四色多项式的四次单位根求值、4 个分解恒等式及 121 个无留白的整系数三次式。 |
| `node caterpillars/check-four-spine-zero.mjs` | 5,202 次低次词公式比较，150 次完整多项式对照，1,959 个总挂叶数至 28 的候选，及 107 个无界类型比较。有限范围的唯一低次与方差并列由八次项区分。 |
| `node caterpillars/check-four-spine-min1.mjs` | 1,695 个低次展开插值点，729 次三次单位根求导，2,202 个证明归约的有限候选对，及 33,201 个挂叶数至 26 的反转代表。 |
| `node caterpillars/check-mixed-marked-palette.mjs` | 219,528 个非负进位向量、16,807 个带符号向量、4,096 对六点标签、496 次方差和 372 次四阶放置核对。 |
| `node caterpillars/check-fourth-root-jet.mjs` | 280 次直接多项式的四次单位根二阶计算，96 次同余比较、48 次间隔和重建及 24 次零留白核对。 |
| `node caterpillars/check-three-four-spine.mjs`，并分别传入 `--five`、`--six`、`--seven` | 450 个三点余数类型、50,040 个较长类型，214 个非负整数仿射系统均无解，另作 1,770 次完整多项式交叉核对。 |
| `node caterpillars/check-five-spine-min6.mjs` | 1,625 个六叶边界反转代表、3 个较大实例、2,371 个五叶校正、1,081 个四叶校正及 192 个奇数脊长实例。 |
| `node caterpillars/check-five-spine-five-leaf.mjs` | 3,996 个五叶范围内的反转代表、1,069,530 次跨中央值候选查找、36 对低次项和方差并列，全部由十二次项区分。另有 1,728 次三次单位根相位核查。 |
| `node caterpillars/negative-three-shape-inversion.mjs` | 对照跨度至 13 的 4,222 个反转代表，恢复 4,201 个距离求值桶并核对其中 21 对歧义。八点长跨度实例最大到 2,400。 |
| `node caterpillars/check-five-spine-cubic-boundary.mjs` | 1,498 组五叶边界仿射比较，1,493 组算术矛盾，最后五组前缀奇偶不同，另有 92 次完整多项式对照。 |
| `node caterpillars/check-five-spine-min4.mjs` | 50,500 个四叶类型，22,219 组仿射比较，剩余 10,427 个整数奇偶类全部由单位根或小模数排除。另有 133 次完整多项式对照。 |
| `node caterpillars/check-five-spine-even-four.mjs` | 四组模 24 规约、六类模 12 相位及 1,692 个有界比较，另重放一对五阶展开并列的完整多项式。 |
| `node caterpillars/check-four-long-spine.mjs` | 精确排除四点与六至九点的跨长度比较，另有 104 次完整多项式交叉核对。 |
| `node caterpillars/check-two-asymmetric-mirror-pairs.mjs` | 8,191 个镜像前缀检查、12 个配对边区间检查和 8 次两个单位根的多项式求值核对。 |
| `node caterpillars/check-four-five-low-min.mjs` | 最低次数三的 179 个精确实例与最低次数四的 69 个无解仿射系统，另有 10 次完整多项式对照。 |
| `node caterpillars/check-four-five-high-min.mjs` | 最低次数五及六的 10,101 个无解仿射比较，另有 314 次完整多项式独立核对。 |
| `node caterpillars/check-five-spine-single-three.mjs` | 648 个低次项对照、4 对须用七阶单位根统计区分的例子、80 个三叶门槛展开对照。 |
| `node caterpillars/check-five-spine-long-degree.mjs` | 十一、十二、十三点主干的八次系数上界分别为 21、20、8，另检查三个五点目标的八次系数。 |
| `node caterpillars/check-mirror-tail-residues.mjs` | 43,344 次尾段穷举对照、12 个放缩实例、3 个已知同粗余数例和 2 次完整四色多项式的四次单位根二阶核对。 |
| `node caterpillars/check-five-spine-multiple-threes.mjs` | 1,534 次低次系数、1,431 次方差、95 个十一次系数轮廓、704 次异侧差式，以及 32 个有限算术候选、17 个边界代换及 5 对最终候选。 |
| `node caterpillars/check-five-spine-single-three-boundary.mjs` | 2,772 个十一次系数实例，含 1,926 次同轮廓直接对照，另有 7 对在三次单位根处第三、五或七阶分离的实例。 |
| `node caterpillars/check-five-longer-spine.mjs` | 10,834,405 对无界余数类型的精确仿射比较，484 次完整多项式对照，另有 12,348 个次低系数截断核对。两个位置参数可指定最低次数和竞争主干长度。各分支计数见[跨长度定理](five-spine-longer-comparisons.md)。 |
| `node caterpillars/check-six-spine-central-difference.mjs` | 21 个精确插值点、45 次完整四色多项式的正色项对照，以及 48 次中央唯一最小值的单位根展开。 |
| `node caterpillars/check-mirror-moment-margins.mjs 17` | 494 对同方差定向模板，其中 472 对同距。另有 1,039 次卷积系数、214,920 次留白比较、1,917 次边界首项核对、12 次临界余数及 72 次完整四色多项式对照。 |
| `node caterpillars/check-five-spine-three-leaf-recognition.mjs` | 192 次八次系数、25 次九次系数、36 对完整多项式的二阶展开，另直接比较六个相对相位。 |
| `node caterpillars/check-five-spine-even-three-centers.mjs` | 6,561 个代表和 2,482 对仿射比较。末尾 315 个整数格奇偶子类分别模二或模三排除。54 个完整多项式复核系数与展开。 |
| `node caterpillars/check-five-spine-end-three-low.mjs` | 512,703 个模 24 余数与标记组合、4 对固定偶位候选及 518 组实际多项式比较，最高用到单位根第八阶。 |
| `node caterpillars/check-five-spine-end-three-high-center.mjs` | 1,512 组完整多项式的低次系数与方差差式，22 对须用五阶、23 对须用六阶单位根分离的实例。 |
| `node caterpillars/check-five-spine-low-degree.mjs` | 最低次数三的 6,025 对仿射比较。最后三个余数类型各用 10 个完整多项式复核方差与单位根二次项。 |
| `node caterpillars/check-five-spine-low-degree-four-families.mjs` | 44 个完整多项式复核两类最低次数四的最低两次系数。 |
| `node caterpillars/check-five-spine-degree-four-within.mjs` | 13,073 对仿射比较，144 个同代表整数格的方向消元，及末尾六格的模三矛盾与 36 个差式复核。 |
| `node caterpillars/check-five-spine-low-degree-five-large.mjs` | 2,000 个完整多项式中含 658 个最低次数五的样本和 66 个高系数样本，另核对 231 个六次项、286 个方差和两个有限例外。 |
| `node caterpillars/check-five-spine-degree-five-small.mjs` | 71,011 个余数类型的 92,877 对同键比较。最后七个整数格由低次系数和三次单位根处的解析判据排除。 |
| `node caterpillars/check-five-spine-degree-six.mjs` | 95,400 个类型、117,954 次比较，最后四格由中央零叶的解析公式关闭。另核对 144 个中央零叶实例、288 次素数幂提升及 12 个完整多项式的四、五阶展开。 |
| `node caterpillars/check-five-spine-degree-seven-unit.mjs` | 81,345 个类型、136,669 次比较。最后 343 个整数格由二次消元与分支排除。90 个完整多项式复核低次系数、模十三求值和三次单位根四阶展开。 |
| `node caterpillars/check-five-spine-degree-seven-multiple.mjs` | 162,048 个类型、238,748 次比较。所有剩余格符合[末端两叶引理](five-spine-even-two-terminal.md)的假设。 |
| `node caterpillars/check-five-spine-even-two-terminal.mjs` | 四维单纯形上 35 个完整多项式确定十次系数公式，此外逐个复核 12 个端点余数的六阶差式。 |
| `node caterpillars/check-six-spine-degree-four.mjs` | 5,508 个类型、8,958 次同键比较，全部非空整数格强制逐点相同。另有 60 个完整多项式核对前七次及模十三。 |
| `node caterpillars/check-six-spine-degree-five.mjs` | 111,095 个类型、153,866 次同键比较，381 个最后整数格经二次细化全部完成。另核对 118 个完整多项式。 |
| `node caterpillars/check-six-spine-degree-six.mjs`，分别另传入 `1`、`2` | 419,713 个类型、723,281 次同键比较，最后 415 个整数格由二次细化全部完成。每组另用 64 个完整多项式核对。 |
| `node caterpillars/check-six-longer-spine.mjs` | 2,763 对同键跨长度类型、126 次完整多项式交叉核验。包含六点最低次数四至六的完整比较及最低次数七对十一、十二点主干的比较。另有两组截断系数下界对照。 |
| `node caterpillars/check-six-spine-high-even.mjs` | 84 个负一二阶公式样本、112 个四次单位根展开、64 个奇偶模式、28 个全奇公式实例，以及 35 个相应的完整多项式对照。另核验 24 个五叶边界与 18 个七叶末端比较。 |
| `node caterpillars/check-six-spine-degree-seven-low.mjs 1` | 21,600 个余数类型、70,488 次同键比较，最后 16 个奇偶子格均排除。另有 96 个完整多项式对照。 |
| `node caterpillars/check-six-spine-degree-seven-low.mjs 2 r`，其中 `r` 依次为零至五 | 202,930 个余数类型、903,782 次同键比较，最后 445 个整数格全部完成。另有 576 个完整多项式对照。 |
| `node caterpillars/check-six-spine-degree-seven-high.mjs`，分别另传入 `3`、`4` 及不传参数 | 548,920 个余数类型、841,046 次同键比较，最后 446 个整数格全部完成。另有 192 个完整多项式对照。 |
| `node caterpillars/check-six-longer-seven.mjs`，分别传入 `7`、`8`、`9`、`10` | 365,825 对跨长度类型、23,706 个整数格，最后 81 个奇偶子格由精确二次归约排除。 |
| `node caterpillars/check-six-spine-degree-eight-unit.mjs` | 检查 32 个最终余数类型、126 个完整多项式、243 项低叶修正及 10,000 个截断最低项。 |
| `node caterpillars/check-six-thirteen-degree-eight.mjs` | 24,696 个六点和 105,046 个十三点余数类型，无共同键。另有 13,740 次完整多项式对照。 |
| `node caterpillars/check-six-longer-fourteen.mjs` | 81,000 个六点和 228,095 个十四点余数类型，无共同键。另有 7 个最小偏差及 6 个一般完整多项式对照。 |
| `node caterpillars/check-six-longer-eight.mjs`，分别传入七至十二点长度 | 96,329,082 个较长余数类型，1,122,806 对同键类型，352 个最后奇偶子格全部排除。另有 666 个完整多项式对照。 |
| [六点最低次数八的类内脚本](check-six-spine-degree-eight.mjs) | 全部首项系数的 203,472 个余数类型、622,005 对同键比较和 1,248 个完整多项式对照。各分区命令见[证明](six-spine-degree-eight.md)。 |
| [六点最低次数九的类内脚本](check-six-spine-degree-nine.mjs) | 首项系数至少为三的分区共 134,757 个余数类型、353,163 对同键比较和 640 个完整多项式对照。[各分区的范围与命令](six-spine-degree-nine.md) |
| [六点最低次数九的跨长度脚本](check-six-longer-nine.mjs) | 131,894,561 个剪枝后较长代表、4,396,811 对同键类型，最后 1,400 个子格全部排除。[各长度的复演命令](six-spine-longer-degree-nine.md) |
| [三叶分支](six-spine-ninth-low-weight.md)的四个运行分区 | 72,332 个余数类型、774,097 对同键比较和 256 个完整多项式对照，零未决格。 |
| [四叶边界分支](six-spine-ninth-fourth-boundary.md)的三个分区 | 覆盖 35,560 个含四叶余数类型，221,829 对同键比较和 192 个完整多项式对照，零未决格。 |
| [五叶边界分支](six-spine-ninth-five-leaf-endpoint.md)的三个分区 | 覆盖 35,560 个含五叶余数类型，197,856 对同键比较和 192 个完整多项式对照，零未决格。 |
| [六叶边界分支](six-spine-ninth-six-leaf-boundary.md)的两个分区 | 覆盖 35,560 个含六叶余数类型，317,091 对同键比较和 128 个完整多项式对照，零未决格。 |
| [三次单位根边界脚本](check-six-omega-boundaries.mjs) | 64 个完整多项式、384 个精确展开对照，另核对 41 个四叶首项、37 个五叶首项和 25 个六叶首项。 |
| [四叶、五叶与六叶端点算术脚本](check-six-spine-four-leaf-endpoint.mjs) | 2,970 个二次量组合插值点、220 个三阶式插值点和 44 个完整多项式对照。 |
| [全偶平衡跨六叶边界脚本](check-six-spine-even-balanced-six-boundary.mjs) | 64 个完整多项式和三次单位根余式的六叶计数核对，165 个斜率差恒等式插值点。 |
| [全高叶模十二异型比较](check-six-high-cross-phases.mjs) | 1,493,856 个反转余数代表、6,240 对同键不同类型、1,624 个非空方向格，零未决格。[证明及命令](six-spine-high-cross-phases.md) |
| [全高叶同余数重建](six-spine-high-same-phases.md) | 1,493,856 个反转代表经四级排除，计数依次为 10,785、2,662、125、零。最后 16 个由收缩回文证明，109 个使用模三十六检验，覆盖 2,106,081 个参数余数。 |
| [精确删色根脚本](check-six-high-hensel-root.mjs) | 模十三的两个最后证书满秩。在 2,662 个类型的完整复演里，一次秩排除 1,491 个，回文秩排除 1,046 个。 |
| [无条件交替和脚本](check-six-spine-alternating-sums.mjs) | 262,144 个三、四叶修正范数核对、2,002 个单位根展开、201 个完整多项式、4,096 个全偶计数、15,552 个唯一四叶端点消失判据和 78 个第十一次系数核对。 |
| [孤立最小内点脚本](check-six-spine-isolated-minimum.mjs) | 144 个单点表达式的低系数、27 个独立单位根展开、6 个完整多项式及四种消失阶。 |
| [全偶四叶端点脚本](check-six-spine-even-four-endpoint.mjs) | 120 个线性组合插值点、21 个完整多项式，核验四、六叶低次修正。 |
| [全奇外侧五叶点脚本](check-six-spine-odd-five-outer.mjs) | 96 个完整多项式的五叶修正和 729 组方向二次式差。 |
| [全奇三叶端点脚本](check-six-spine-degree-nine-odd-three-endpoint.mjs) | 552 个低次系数组、32 个五阶展开、371 对方向比较。 |
| [高阶有符号单位根脚本](check-six-spine-signed-higher-jet.mjs) | 128 个完整多项式的 256 组四阶展开、一个由新仿射约束完成的四叶格和两组身份检查。 |
| `node caterpillars/check-six-spine-degree-nine-two-leaf-endpoint.mjs` | 56 个整数单纯形插值点、56 个独立完整多项式和 32 个五叶修正。 |
| `node caterpillars/check-six-spine-degree-nine-second-position.mjs` | 56 个插值点、56 个完整多项式和 56 个交换方向方差核对。 |
| `node caterpillars/check-six-spine-degree-nine-three-leaf-endpoint.mjs` | 两个同余相位的 42 个二次式核对、126 个低次式插值点和 21 个完整多项式交叉核验。 |

## Lean

使用官方 Lean 4.24.0 Windows x86-64 发行版本，Lean 提交为 `797c613eb9b6d4ec95db23e3e00af9ac6657f24b`。发行包 SHA-256 与上游公布的 `79538bdf102cb03d64b1930a96bfb5b3f52f01b21d8bac8b5d693d2e06a2d5a7` 一致。证明使用发行版自带的 `Lean` 与 `Std` 模块。 [官方发行文件](https://github.com/leanprover/lean4/releases/expanded_assets/v4.24.0)

仓库的 `lean-toolchain` 固定为 Lean 4.24.0。用 Elan 或独立发行版在 `PATH` 中提供该版本，然后从仓库根目录运行。

```powershell
lean --version
lean --root=caterpillars caterpillars/Caterpillars.lean
```

以警告作为错误运行，退出码为 0。两个端点的公理审计输出如下。

```text
'Caterpillars.ps3_swap' depends on axioms: [propext, Classical.choice, Quot.sound]
'Caterpillars.ps2_swap_ne' depends on axioms: [propext, Classical.choice, Quot.sound]
```

公理列表均为 Lean 的标准基础公理。`ps3_swap` 对所有整数求值点验证三色递推相等。`ps2_swap_ne` 对奇数总边界长度在求值点 2 验证二色递推不等。形式化对象为部件序列及其算术递推。真实图着色与递推的对应、四项中间块的分类、距离方差定理及有限枚举的完备性由数学文字论证。 [Lean 源码](Caterpillars.lean) · [主证明](PROOF.md) · [四色分离定理](ps4-separation.md)

本轮用同一命令验证下列算术模块。将 `Caterpillars` 换成相应文件名即可复现，公理审计仅列出标准基础公理。四色重建的图论及概率部分见各自的文字证明。

| Lean 模块 | 范围 |
| --- | --- |
| [BlockReversal.lean](BlockReversal.lean) | 最高非零系数的余数判据，以及对齐后外侧数位串取值的单射性。 |
| [ElongatedBistarArithmetic.lean](ElongatedBistarArithmetic.lean) | 混合奇偶距离差的严格正性及由和、积恢复端点参数。 |
| [MarkedPartArithmetic.lean](MarkedPartArithmetic.lean) | 奇数例外部件的一阶导数分解及提出的模 3 余因子。 |
| [ThreeEvenPartsArithmetic.lean](ThreeEvenPartsArithmetic.lean) | 二阶统计量的线性分离、协方差系数、回文因式的系数界及方向项的唯一最高次与非零余数。 |
| [CyclotomicArithmetic.lean](CyclotomicArithmetic.lean) | 三次单位根展开的导数分解、符号判定与余数唯一性，以及偶数主干同相位四叶候选的平方差下界。 |
| [StructuralArithmetic.lean](StructuralArithmetic.lean) | 四元主特化关系、余式最高次数及稀疏改动位置的算术引理。 |
| [FourEvenPartsArithmetic.lean](FourEvenPartsArithmetic.lean) | 三阶颜色恒等式、回文系数界及符号参数枚举的模 4 排除。 |
| [LeafAmplificationArithmetic.lean](LeafAmplificationArithmetic.lean) | 标签和的商余解码、各组单项式的指数单调性、次数界的矛盾及双点标记算术。 |
| [ThreeColorPathArithmetic.lean](ThreeColorPathArithmetic.lean) | 偶长路径的奇偶判定、反射前缀步长及相邻镜像核的递推算术。 |
| [TwoDeviationsArithmetic.lean](TwoDeviationsArithmetic.lean) | 两种偏离的反转、偶数和奇数情形的行列式分解及混合情形模 3 判别。 |
| [ThreeSpineOrdinaryArithmetic.lean](ThreeSpineOrdinaryArithmetic.lean) | 三点短主干的方差差式和从模六余数与低次系数确定中央挂叶数。 |
| [FourSpineArithmetic.lean](FourSpineArithmetic.lean) | 四点主干的方差、九阶及十阶系数差，低挂叶点的整数消除，以及三叶边界符号分类的二次式与九阶判别。 |
| [OneGapArithmetic.lean](OneGapArithmetic.lean) | 五点距离反演的中心算术，以及单例外间隔的长度比较和第三距离判定。 |
| [SixMarkArithmetic.lean](SixMarkArithmetic.lean) | 六点固定分支的因式分解、跨分支 20 项恒等式、负三进位及模三首项判定。 |
| [DominantSpineEndArithmetic.lean](DominantSpineEndArithmetic.lean) | Wronskian 次数预算、定根恢复的偏移与系数判定，以及相同分支的消失阶整除。 |
| [MarkedMarginsArithmetic.lean](MarkedMarginsArithmetic.lean) | 导数投影、留白首项模三、内部项次数比较及导数候选总留白界。 |
| [SevenMarkEnergy.lean](SevenMarkEnergy.lean) | 七点负三进位分支使用的最低指数模三算术。 |
| [SevenHomometricArithmetic.lean](SevenHomometricArithmetic.lean) | 七点导数歧义族的算术恒等式及区别它们的四阶项的次数。 |
| [TwoHeavySpineEndsArithmetic.lean](TwoHeavySpineEndsArithmetic.lean) | 两个重端的次数预算及配对、双端禁色变换及对角差递推。 |
| [EightMarkedArithmetic.lean](EightMarkedArithmetic.lean) | 八点四阶比较的系数预算和无界留白的归约。 |
| [EvenMarkedSignedArithmetic.lean](EvenMarkedSignedArithmetic.lean) | 负一二阶的局部投影、八点实例的严格符号，以及网格镜像数的模三与次数判据。 |
| [EightMarkedFamilyArithmetic.lean](EightMarkedFamilyArithmetic.lean) | 八点双参数族中的最高项压缩、四阶矩系数及剩余赋值比较。 |
| [TwoHeavySpineMarkersArithmetic.lean](TwoHeavySpineMarkersArithmetic.lean) | 重脊点分离的次数门槛、交比的系数、外侧共同比例和两中间点的有限首项表。 |
| [HeavyMarkedSpineArithmetic.lean](HeavyMarkedSpineArithmetic.lean) | 商余解码、Wronskian 次数预算、混合矩的颜色算术、镜像数位和左右方向的模三判据。 |
| [NegativeBaseDistance.lean](NegativeBaseDistance.lean) | 两类通用负底数进位、末位唯一性和一般配色数的四阶位置系数。 |
| [FourSpineTwoLeavesArithmetic.lean](FourSpineTwoLeavesArithmetic.lean) | 八次项与方差的消元、无界参数的不等式、201 个有限边界候选及两组方差并列的排除。 |
| [EightCentralGapArithmetic.lean](EightCentralGapArithmetic.lean) | 八点无界同距族在零留白时的误差界与非零符号判据。 |
| [FourSpineZeroArithmetic.lean](FourSpineZeroArithmetic.lean) | 内部零挂叶时的消元、无上界分支判别和总挂叶数至 28 的并列枚举。 |
| [FourSpineOneLeafArithmetic.lean](FourSpineOneLeafArithmetic.lean) | 一叶边界的方差消元、有限范围的推出及全部 2,202 个有限比较。 |
| [MixedMarkedPaletteArithmetic.lean](MixedMarkedPaletteArithmetic.lean) | 带权放置的模三判据、六点带权歧义的退化和平衡进位。 |
| [FourthRootJetArithmetic.lean](FourthRootJetArithmetic.lean) | 四次单位根二阶统计中的系数、边界余类和指数比较。 |
| [ShortSpineCrossLengthArithmetic.lean](ShortSpineCrossLengthArithmetic.lean) | 核验三点与四点比较中的全部 50 个无界非负整数仿射系统。 |
| [ThreeFiveSpineArithmetic.lean](ThreeFiveSpineArithmetic.lean) | 核验三点与五点比较中的全部 130 个无界非负整数仿射系统。 |
| [ThreeSixSpineArithmetic.lean](ThreeSixSpineArithmetic.lean) | 核验三点与六点比较中的全部 34 个无界非负整数仿射系统。 |
| [FiveSpineSixLeavesArithmetic.lean](FiveSpineSixLeavesArithmetic.lean) | 两个整系数二次型的联合单射性、边界校正和固定偶位时的方向判别。 |
| [FiveSpineFiveLeafArithmetic.lean](FiveSpineFiveLeafArithmetic.lean) | 固定中央挂叶数时的模四消元、跨中央值的同余及三次单位根处分离所用的奇系数。 |
| [NegativeThreeInversionArithmetic.lean](NegativeThreeInversionArithmetic.lean) | 平方差、低位余数规约及中点的算术。 |
| [FiveSpineCubicBoundaryArithmetic.lean](FiveSpineCubicBoundaryArithmetic.lean) | 五叶边界的全部 1,493 组非负整数仿射矛盾。 |
| [FiveSpineFourLeafResidues.lean](FiveSpineFourLeafResidues.lean) | 四叶边界中 11 个较大模数的无解证书。 |
| [FiveSpineEvenFourArithmetic.lean](FiveSpineEvenFourArithmetic.lean) | 偶位四叶独立证明中的代数消元、无界尾部界及 1,692 次有限比较。 |
| [FourLongSpineArithmetic.lean](FourLongSpineArithmetic.lean) | 四点跨长度排除所用的整数列变换、模算术及插值。 |
| [TwoAsymmetricMirrorPairsArithmetic.lean](TwoAsymmetricMirrorPairsArithmetic.lean) | 两个单位根的配对边计数及抵消上界。 |
| [FourFiveLowMinArithmetic.lean](FourFiveLowMinArithmetic.lean) | 四点与五点的 69 个低次非负整数仿射矛盾。 |
| [FourFiveHighMinimumArithmetic.lean](FourFiveHighMinimumArithmetic.lean) | 四点与五点的 398 个最后整数格无解证书。 |
| [FiveSpineSingleThreeArithmetic.lean](FiveSpineSingleThreeArithmetic.lean) | 单处三叶的二次型单射性、斜率比较、七阶区分的指数差。 |
| [MirrorTailResiduesArithmetic.lean](MirrorTailResiduesArithmetic.lean) | 镜像尾段判据所用的模三、模四与放缩算术。 |
| [FiveSpineMultipleThreesArithmetic.lean](FiveSpineMultipleThreesArithmetic.lean) | 多三叶五点类的有限排除、方差移项和十一次系数边界不等式。 |
| [FiveSpineSingleThreeBoundaryArithmetic.lean](FiveSpineSingleThreeBoundaryArithmetic.lean) | 中央三叶的模三误差上界、偶位三叶的参数整除、五叶端点的相位差及剩余的中央值差。 |
| [FiveLongerSpineArithmetic.lean](FiveLongerSpineArithmetic.lean) | 五点零位模式表和次低系数下界、十三点最小次数的零位算术及模七单位的六周期。 |
| [SixSpineCentralDifferenceArithmetic.lean](SixSpineCentralDifferenceArithmetic.lean) | 六点固定中央叶数差的二次型分离与中央最小值的消失阶判别。 |
| [MirrorMomentMarginsArithmetic.lean](MirrorMomentMarginsArithmetic.lean) | 四阶矩与卷积系数、等留白与不等留白的赋值比较以及临界余数。 |
| [FiveSpineThreeLeafRecognitionArithmetic.lean](FiveSpineThreeLeafRecognitionArithmetic.lean) | 三叶门槛与三个奇位皆两叶的低次算术，以及二阶分离所用的六相位排除。 |
| [FiveSpineEvenThreeCentersArithmetic.lean](FiveSpineEvenThreeCentersArithmetic.lean) | 覆盖 315 个整数格奇偶子类的 17 种模二与模三证书。 |
| [FiveSpineEndThreeLowArithmetic.lean](FiveSpineEndThreeLowArithmetic.lean) | 端点三叶且中央四叶的消元、七个余数分支的后续边界和八阶幅度预算。 |
| [FiveSpineEndThreeHighCenterArithmetic.lean](FiveSpineEndThreeHighCenterArithmetic.lean) | 端点三叶且中央至少五叶的同方差消元、有限分解与相位互斥。 |
| [FiveSpineLowDegreeArithmetic.lean](FiveSpineLowDegreeArithmetic.lean) | 最低次数三的零权位置、二次式方向差、方差消元和最终符号矛盾。 |
| [FiveSpineDegreeFourFamiliesArithmetic.lean](FiveSpineDegreeFourFamiliesArithmetic.lean) | 最低次数四两类的系数分离、固定奇位时的方差分离。 |
| [FiveSpineDegreeFourWithinArithmetic.lean](FiveSpineDegreeFourWithinArithmetic.lean) | 二次型的方向差，以及最低次数四的最后六格所用的方差因式与模三矛盾。 |
| [FiveSpineDegreeFiveLargeArithmetic.lean](FiveSpineDegreeFiveLargeArithmetic.lean) | 最低次数五高系数分支的两个整数二次式单射性与六次系数不等式。 |
| [FiveSpineDegreeFiveSmallArithmetic.lean](FiveSpineDegreeFiveSmallArithmetic.lean) | 最低次数五低系数分支最后七格的平方和、候选和的因式分解及整数整除。 |
| [FiveSpineDegreeSixArithmetic.lean](FiveSpineDegreeSixArithmetic.lean) | 最低次数六的中央零叶乘积展开、方差差、半整数矛盾和首阶提升。 |
| [FiveSpineDegreeSevenMultipleArithmetic.lean](FiveSpineDegreeSevenMultipleArithmetic.lean) | 七次项系数至少二的解析算术引理。 |
| [FiveSpineEvenTwoTerminalArithmetic.lean](FiveSpineEvenTwoTerminalArithmetic.lean) | 末端两叶引理的二项式差、模十二指数与六阶幅度预算。 |
| [LeafExponentLiftingArithmetic.lean](LeafExponentLiftingArithmetic.lean) | 素数幂提升所用的二次幂展开、奇数幂提升及一阶乘积恒等式。 |
| [SixSpineDegreeFourArithmetic.lean](SixSpineDegreeFourArithmetic.lean) | 两个零权位置、余数代表范围与最后两个仿射格的奇偶矛盾。 |
| [SixSpineDegreeFiveArithmetic.lean](SixSpineDegreeFiveArithmetic.lean) | 零色位置表、四形态覆盖、有限模周期与低次项二项式。 |
| [SixSpineDegreeSixArithmetic.lean](SixSpineDegreeSixArithmetic.lean) | 零色位置表、六次首项上界、自由位置的最低权下界与两种模算术。 |
| [SixLongerSpineArithmetic.lean](SixLongerSpineArithmetic.lean) | 15 个最低次数五的跨长度仿射系统及四个次数与参数下界。 |
| [SixSpineHighParityArithmetic.lean](SixSpineHighParityArithmetic.lean) | 全奇与全偶比较中的导数消元、中央值模限制、五叶及七叶加权修正与末端整数矛盾。 |
| [SixSpineDegreeSevenLowArithmetic.lean](SixSpineDegreeSevenLowArithmetic.lean) | 最低权零色表、步长六和十二的余数变化及模幂周期。 |
| [SixSpineDegreeSevenHighArithmetic.lean](SixSpineDegreeSevenHighArithmetic.lean) | 六点完整的最低权零色表、七次首项系数上界十四、固定大挂叶点的权界及十次系数三次项的消去。 |
| [SixSpineCrossLengthSevenArithmetic.lean](SixSpineCrossLengthSevenArithmetic.lean) | 跨长度比较的零位权界、长度界和模十三周期。 |
| [SixSpineDegreeEightOddEndpointArithmetic.lean](SixSpineDegreeEightOddEndpointArithmetic.lean) | 全奇一叶端点的两组零位、端点识别算术、低叶校正及二次因子检查。 |
| [SixFourteenSpineArithmetic.lean](SixFourteenSpineArithmetic.lean) | 最低次数八时十三点、十四点竞争者的次低项上界，以及十六阶的六点算术。 |
| [SixSpineDegreeEightCrossArithmetic.lean](SixSpineDegreeEightCrossArithmetic.lean) | 正色重染、正色段合并、余数幂周期及跨长度次低项的斜率界。 |
| [SixSpineDegreeEightArithmetic.lean](SixSpineDegreeEightArithmetic.lean) | 六点八次首项上界、有限幂周期和最后两个无界形状的整数消元。 |
| [SixSpineDegreeNineTwoLeafEndpoint.lean](SixSpineDegreeNineTwoLeafEndpoint.lean) | 二叶端点的奇偶消元及第二点两叶的交换方向模三矛盾。 |
| [SixSpineDegreeNineArithmetic.lean](SixSpineDegreeNineArithmetic.lean) | 九次最低项的零位权界、低次式降阶与类内末端算术。 |
| [SixSpineCrossLengthNineArithmetic.lean](SixSpineCrossLengthNineArithmetic.lean) | 九次跨长度的截断、低项下界表、十五点结构以及最大首项系数边界。 |
| [SixSpineDegreeNineThreeLeafEndpoint.lean](SixSpineDegreeNineThreeLeafEndpoint.lean) | 三叶端点重建所用的线性斜率奇偶判据及翻转中央差的幅度界。 |
| [SixSpineAlternatingSumsArithmetic.lean](SixSpineAlternatingSumsArithmetic.lean) | 交替和的模十二平方间隔和全偶四叶加权数唯一性。 |
| [SixSpineEvenBalancedSixBoundaryArithmetic.lean](SixSpineEvenBalancedSixBoundaryArithmetic.lean) | 六叶加权数的整除、有限平方判定和镜像和的矛盾。 |
| [SixSpineIsolatedMinimumArithmetic.lean](SixSpineIsolatedMinimumArithmetic.lean) | 最小点分离的重数预算、最小叶数唯一性和跨位置比较。 |
| [SixSpineEvenFourEndpointArithmetic.lean](SixSpineEvenFourEndpointArithmetic.lean) | 全偶四叶端点的六叶修正与中央和整除矛盾。 |
| [SixSpineOddFiveOuterArithmetic.lean](SixSpineOddFiveOuterArithmetic.lean) | 外侧五叶点的加权修正界、同时翻转的方程消元及奇偶判据。 |
| [SixSpineOmegaBoundaryArithmetic.lean](SixSpineOmegaBoundaryArithmetic.lean) | 单位根边界的次数界、三叶展开、四叶与五叶端点奇偶判据和六叶余项首系数。 |
| [SixSpineFourLeafEndpointArithmetic.lean](SixSpineFourLeafEndpointArithmetic.lean) | 四叶、五叶与六叶端点的相位消元与中央差翻转矛盾。 |
| [SixSpineHighCrossPhasesArithmetic.lean](SixSpineHighCrossPhasesArithmetic.lean) | 高叶模十二比较的有限域幂周期、立方差与参数移位。 |
| [SixSpineHighHenselArithmetic.lean](SixSpineHighHenselArithmetic.lean) | 模十三的两个可逆矩阵，模 169 的两组根与非零导数。四个端点无公理依赖。 |
| [SixSpineDegreeNineOddThreeEndpoint.lean](SixSpineDegreeNineOddThreeEndpoint.lean) | 全奇三叶端点的次低切换、差值界与方向判别。 |
