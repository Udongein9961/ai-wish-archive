# 六点主干的五叶边界重建

**定理。** 设六点主干毛虫树各点至少五叶，且至少一处恰挂五叶。普通四色主特化在所有毛虫树中唯一确定原树。其余挂叶数无上界。

由[此前的长度与低叶结果](six-spine-degree-nine-global.md)，同多项式的候选也有六点主干且各处至少五叶。无序交替和 $\{A,B\}$ 与总挂叶数 $T$ 由多项式确定。设 $K=2(b+e)+c+d$、$h=b+e$、$z=c-d$。无四叶点时十一阶给出 $K$，而两倍十二阶系数在扣除已知项后给出 $z^2-4h+2M_5$。这里 $M_5$ 是五叶位置数按端点权一、内点权二的加权和。因为 $z\equiv K\pmod2$，所以 $M_5$ 的奇偶可读出。$M_5$ 为奇当且仅当恰有一个五叶端点，故两棵候选的 $M_5$ 奇偶必相同。[低阶系数](six-spine-central-difference.md#奇偶叶数和及低次系数) · [Lean 奇偶性](SixSpineOmegaBoundaryArithmetic.lean)

固定五叶位置，余处用 $r+6n$ 表示，其中 $6\le r\le11$，$n\ge0$。$M_5$ 为奇的分区恰包含两个端点中仅一个挂五叶的目标。反转下该分区有 14,406 个余数类型、83,484 个同键比较。应用与[四叶边界](six-spine-ninth-fourth-boundary.md)相同的精确余数和仿射、二次条件。第一次完整回放仅余两个同相位比较格，两边都有共同的有序 $A,B,K$，首点恰五叶、其余均至少七叶，且逐点挂叶数均满足模四相位 $(1,2,2,2,2,1)$。

## 两个最后的无界比较格

在上述相位下令 $w=A-B$，$Z=z^2-4h$，$W$ 为四颜色整数化方差、$D=[s^2]P_4(-1+s)$、$I=\operatorname{Re}[s^2]P_4(i+s)$。设 $Q=4\widetilde J_{13}-KZ$，其中 $\widetilde J_{13}$ 扣掉纯交替词的四阶叶升权。五叶端点在十二、十三阶的低项修正分别为 $1$ 与 $A+3$。因此 $Z,Q$ 是相同多项式必须相同的统计量。在共同的 $A,B,K$ 下，有两个精确差分恒等式。

$$
\begin{aligned}
\Delta(-849W-1498D+3300I+89328Q)
&=96\big(({-7607A-745B+4208K+47817})\Delta h+761w\Delta z\big),\
\Delta(-227W+222D-12I+44664Z)
&=32\big((1362A-1413B+15K-9380)\Delta h+12w\Delta z\big).
\end{aligned}
$$

相同多项式使左端为零。右端消元得 $(-606A+573B+21K+4144)\Delta h=0$。因为 $A,B\equiv1$ 且 $K\equiv0\pmod4$，系数模四为三，故 $h=h'$。公共 $Z$ 给出 $z'=z$ 或 $z'=-z$。

若发生非零翻号，$W,Q$ 中的 $z$ 一次项系数分别为 $48(-5A+B+2K-2h+20)$ 与 $2(-4A+2K-2h+20)$。两者必须为零，因此 $A=B$ 且 $f=A+B-5+h-K=5$。这与末端至少七叶冲突。于是 $z'=z$，从共同的 $A,B,K,h,z$ 回代得到各处挂叶数相同。

## 精确回放

`node caterpillars/check-six-spine-degree-nine.mjs 2 all 0 no4-five-end` 完整复演 83,484 个比较，另核对 64 个完整多项式。加入上述等式后的完整复演成功退出，未留下未决格。差分恒等式在固定模四相位的 330 个七变量单纯形点上逐项验证。由于每个式子的总次数至多四，这足以核验恒等式。另用完整多项式交叉核验十二和十三阶边界公式。Lean 4 验证最后的模四消元与端点反射矛盾。[差分回放](check-six-spine-four-leaf-endpoint.mjs) · [Lean 算术](SixSpineFourLeafEndpointArithmetic.lean)

## 其余五叶数型

对于各处至少五叶且 $M_5$ 偶的候选，可按三次根余项的第五阶系数 $C_5$ 继续分流。取与[四叶边界](six-spine-ninth-fourth-boundary.md)相同的 $q=\omega+(1-\omega)t$。在第五阶时只能有一个挂五叶的例外点。将其颜色零和三的贡献合并，比例因子为 $(1+\omega^2)(1+2\omega)^5=18+9\omega$，所以 $C_5$ 在固定五叶位及各点模六时可精确计算。$C_5\ne0$ 蕴含至少一处五叶。$C_5=0$ 时保留所有可能的对手，只略去两边都没有五叶的比较。三个分区合起来覆盖任意含五叶的目标及其候选。[系数复核](check-six-omega-boundaries.mjs)

| 分区 | 含五叶目标类型 | 同键比较 | 完整多项式对照 | 未决格 |
| --- | ---: | ---: | ---: | ---: |
| $M_5$ 奇 | 14,406 | 83,484 | 64 | 0 |
| $M_5$ 偶且 $C_5\ne0$ | 15,781 | 33,592 | 64 | 0 |
| $M_5$ 偶、$C_5=0$ 且至少一边有五叶 | 5,373 | 80,780 | 64 | 0 |
| 合计 | 35,560 | 197,856 | 192 | 0 |

```powershell
node caterpillars/check-six-spine-degree-nine.mjs 2 all 0 no4-five-end
node caterpillars/check-six-spine-degree-nine.mjs 2 all 0 no4-five-even-visible
node caterpillars/check-six-spine-degree-nine.mjs 2 all 0 no4-five-even-zero
```

## 六叶边界

在各处至少六叶的分区，可按三次根余项的第六阶系数 $C_6$ 分流。其相比同点用零、三色相位权的比例因子为 $2(1+2\omega)^6=-54$。`no5-six-visible` 与 `no5-six-zero` 的完整复演进一步重建了含六叶位置的所有目标。[六叶定理与复演数据](six-spine-ninth-six-leaf-boundary.md)
