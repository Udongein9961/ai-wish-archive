# Finite bounds for monochromatic sails in Steiner triple systems

[中文说明](#中文说明)

> [!IMPORTANT]
> **AI-assisted research draft · AI 辅助研究草稿**
>
> AI played a substantial role in developing the arguments, writing the code, and preparing this release. This is a preliminary research record shared for discussion and independent verification. It has not undergone formal academic peer review. Errors may remain in the arguments, code, or certificates. The verification receipt describes the specific checks performed. Assess mathematical correctness, originality, and priority independently before relying on the stated results.
>
> 本仓库的数学推导、代码编写和发布整理均有 AI 深度参与。内容属于探索性研究草稿，仅供讨论和独立复核，尚未经正式学术同行评审。论证、代码或证书可能存在错误。已完成的核验仅覆盖[核验记录](VERIFICATION.md)中列出的环节。引用其中的结论前，请独立核查证明和证据。成果的正确性、原创性和首发优先权均须分别判断。

Every red–blue block coloring of every Steiner triple system of admissible order at least **37** contains a monochromatic sail. At order **27**, an explicit coloring avoids monochromatic sails. The exact threshold is therefore one of **31, 33, and 37**. Orders 31 and 33 remain open here.

A Steiner triple system consists of triples called blocks. Each pair of points belongs to exactly one block. A sail consists of three blocks through a center and a fourth block that meets each of the first three away from the center. The choice of the center and the fourth block determines the sail.

| Result | Proof |
| --- | --- |
| Every admissible order at least 39 | A pointwise counting argument and a separate calculation at order 39. [Written proof](sail/ORDER39-EN.md) |
| The remaining upper-bound case, order 37 | A reduction to nine blocks of each color at each point, followed by a finite contradiction with a standard-library Python checker. [Order 37](sail/ORDER37.md) · [Degree reduction](sail/ORDER37-BALANCE.md) |
| Order-27 coloring and an asymptotic upper bound of $49/729$ | A direction coloring on ternary affine spaces, an exact count, and optimality within the specified projection family. [Construction](sail/UPPER.md) |
| General asymptotic lower bound of $3/[2(19+\sqrt{397})]$ | Counts disjoint pairs of opposite-color blocks with weights that depend on the point degrees. [Density proof](sail/RESULT.md) |

In a hypothetical sail-free coloring, there are at most **44 candidate red block-degree distributions at order 31** and **26 at order 33**, up to exchanging colors. The supplement gives the candidate lists, proofs and replay commands. The maximum number of blue blocks on the leaves of seven selected red blocks through one point is at most 16 at these two orders. The corresponding bound on eight selected red blocks is 23 at every order. [Degree distributions and replay](evidence/degree-population/README.md) · [Paired-neighborhood proofs](evidence/paired-neighborhood/README.md) · [Research status](STATUS.md#orders-31-and-33)

## Reproduce the finite checks

Run these commands from the repository root with Python 3.10 or newer and Node.js. The Python replay only uses the standard library and performs exact integer arithmetic. It reconstructs all 14,167 columns before checking the saved multipliers.

```sh
python -I -S sail/balanced-root.py --replay
node sail/upper.cjs
```

The Python replay checks 1,913 nonzero row weights and obtains maximum column coefficient 140 against target 1,000,000,000. The Node.js script enumerates all center–block pairs in the affine examples and obtains 0, 3,888, and 141,912 monochromatic sails at orders 27, 81, and 243 respectively. A separate Node.js script checks the pointwise counting identities in sample colorings.

```sh
node sail/check.cjs
```

With Lean 4.8.0, the following files check the stated arithmetic steps and a finite quotient count.

```sh
lean -s 65536 sail/Bounds.lean
lean -s 65536 sail/Order39.lean
lean -s 65536 sail/Order37Balance.lean
lean -s 65536 sail/Order37Certificate.lean
lean -s 65536 sail/Quotient.lean
```

The combinatorial reductions are in the written proofs. The 37-point matrix and its column evaluation are checked in Python. See the [verification receipt](VERIFICATION.md) for the checks performed on this release.

## Attribution

Granath, Gyárfás, Hardee, Watson, and Wu isolated the two-color sail question, and Gyárfás restated it as Question 2.8. The reference repository published a positive answer for sufficiently large systems on 26 November 2026, using witness parity and a double count. Its formalization gives a sufficient bound of 84, whose first admissible order is 85. This release develops a finite improvement and an affine density calculation. [Original paper](https://doi.org/10.1002/jcd.21585) · [Gyárfás, §2.4](https://real.mtak.hu/162708/1/ejc40.pdf) · [Upstream proof and review](https://github.com/1337isnot1337/solved-conjectures/pull/818) · [Upstream formalization history](https://github.com/1337isnot1337/solved-conjectures/blob/main/HISTORY.md#2026-11-26--the-steiner-triple-system-sail-problem)

The affine example uses the classical six-point blocking set obtained by removing the three vertices of a triangle in PG(2,3). Gyárfás's problem sheet already proposed studying affine triple systems. The bounded literature search found no earlier unrestricted order-37 theorem or the same affine density formula. Worldwide priority remains open. [Blocking-set precedent](https://doi.org/10.1016/S0012-365X(99)00082-5) · [Affine problem sheet](https://www.bsmath.hu/17summer/res2017summer.pdf) · [Additional provenance](STATUS.md)

## 中文说明

Steiner 三元系由称为「块」的三点集合组成，每一对点恰好属于一个块。帆（sail）由经过同一中心的三个块和一个横截块组成。横截块不经过中心，分别与前三个块相交。给所有块染红或蓝，若组成一个帆的四个块同色，就得到一个单色帆。

**主要结论。** 对每个可容许阶 $n\ge37$，任意 Steiner 三元系的任意红蓝块染色都含有单色帆。27 阶有一个无单色帆的显式仿射染色。因此，精确阈值只可能是 **31、33 或 37**。这里的阈值指最小的可容许阶，从这一阶起，所有可容许阶都保证出现单色帆。[39 阶及以上的中文证明](sail/ORDER39.md) · [37 阶证明](sail/ORDER37.md) · [27 阶构造](sail/UPPER.md)

**渐近密度。** 在每个可容许阶上，对所有三元系及其红蓝块染色取最小单色帆比例。这个最小比例的下极限至少为 $3/[2(19+\sqrt{397})]$，约为 3.85%，至多为 $49/729$，约为 6.72%。上界来自仿射构造，并且在文中指定的投影染色类内最优。[密度下界](sail/RESULT.md) · [仿射构造与密度上界](sail/UPPER.md)

**31、33 阶的进展。** 假如存在无单色帆染色，在红蓝互换下，31 阶至多有 **44 种**候选红度分布，33 阶至多有 **26 种**。两阶的存在性问题仍开放。在这两个阶上，任选七个同心红块，其 14 个叶点至多包含 16 个蓝块。任选八个同心红块，其 16 个叶点至多包含 23 个蓝块，这一界对所有阶适用。[度数分布与复算](evidence/degree-population/README.md) · [局部块数证明](evidence/paired-neighborhood/README.md#中文核验范围) · [研究状态](STATUS.md#orders-31-and-33)

**如何复现。** 从仓库根目录用 Python 3.10 或更新版本重放 37 阶证书。脚本只用标准库，以整数算术重新生成 14,167 列并检查存档权重。两个 Node.js 脚本分别核对仿射例子的计数和样本染色的逐点恒等式。Lean 4.8.0 检查算术推论和有限商空间计数，组合归约见书面证明。[运行命令](#reproduce-the-finite-checks) · [核验记录](VERIFICATION.md)
