# Finite bounds for monochromatic sails in Steiner triple systems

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

For orders 31 and 33, the larger research project established necessary conditions for a counterexample. Up to exchanging red and blue, at most 44 and 26 red-degree distributions respectively passed those conditions. The complete proof material in this release concerns the bounds above. The two open orders are described in the [research status note](STATUS.md).

## Reproduce the finite checks

Run these commands from the repository root with Python 3.10 or newer and Node.js. The Python replay only uses the standard library and performs exact integer arithmetic. It reconstructs all 14,167 columns before checking the saved multipliers.

```sh
python -S sail/balanced-root.py --replay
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
