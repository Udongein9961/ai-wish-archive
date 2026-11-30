# Research status and provenance

Research snapshot dated 28 November 2026, with the public evidence reviewed on 30 November 2026. The investigation of orders 31 and 33 is paused. The unrestricted threshold remains 31, 33, or 37.

## Orders 31 and 33

**Reproved with public replay.** In a sail-free coloring at any order, eight selected red blocks through a point have at most 23 blue blocks on their sixteen other vertices. The extra-pair verification removes the need for an order-specific six-clique exclusion. [Proof and replay](evidence/paired-neighborhood/README.md#adding-the-eighth-pair-to-an-equality-diagram)

**Provisional results pending public verification.** The following statements concern hypothetical sail-free red–blue colorings at orders 31 and 33. Red block degree counts the red blocks through a point. The supplement verifies the local paired-neighborhood theorems and integer separation in eleven supplied degree models. Further order-specific arguments are needed for the full claims below. [Supplement and replay](evidence/paired-neighborhood/README.md) · [Reviewed public snapshot](https://github.com/Udongein9961/steiner-sail-bounds/tree/3194671a96d5ccd037d75792ea80706a4eb53df5)

| Provisional claim | Evidence needed for public verification |
| --- | --- |
| Order 31 permits at most 44 candidate red-degree distributions up to exchanging colors. At least 26 points have degree seven or eight and the rest have degree six or nine. | A complete enumeration of initial profiles, derivations of the constraints for every hypothetical counterexample, and replayable exclusions with a survivor count. |
| Order 33 permits at most 26 such distributions. The degrees lie in seven through nine and at least three differ from eight. | A complete profile enumeration and replayable exclusions, including the separate exclusion of the all-degree-eight profile. |
| At both orders, any seven red blocks through a common center have at most 16 blue blocks contained in their other 14 points. The center may lie on additional red blocks. | Public verification of the host reductions needed to exclude equality when the center has exactly seven red blocks, and of six-clique exclusion for a larger neighborhood. The local equality catalog and extra-leaf step are now replayable. |

A surviving profile specifies counts of points of each degree. Whether any such profile can be realized by a complete system with a sail-free coloring remains open. The 27-point construction and the theorem for every admissible order from 37 onward give the threshold candidates **31, 33, and 37**. [Construction](sail/UPPER.md) · [Upper bound](sail/ORDER37.md)

**已重证并可公开复算。** 在任意阶的无单色帆染色中，任选同一中心的八个红块，其余 16 个点至多包含 23 个蓝块。通过复核第八对叶点的延拓，这个证明已独立于 31、33 阶的六点红团排除。[证明及复算](evidence/paired-neighborhood/README.md#中文核验范围)

**有待公开核验的阶段性结果。** 下表针对 31、33 阶假想的无单色帆红蓝染色。红度指经过一个点的红块数。补充材料已提供局部定理和十一份整数分离证书的公开复算。[补充材料与复算](evidence/paired-neighborhood/README.md#中文核验范围)

| 阶段性主张 | 公开核验所需的证据 |
| --- | --- |
| 31 阶在红蓝互换下至多有 44 种候选红度分布。至少 26 个点的红度为七或八，其余为六或九。 | 完整的初始分布枚举、适用于所有假想反例的约束推导，以及可重放的排除证书和剩余分布计数。 |
| 33 阶至多有 26 种此类候选分布。红度介于七和九之间，且至少三个点的红度异于八。 | 完整的分布枚举和可重放的排除证书，包括全体八度这一分布的单独排除。 |
| 两阶均可任选经过同一中心的七个红块，其余 14 个点至多包含 16 个蓝块。中心还可以经过其他红块。 | 仍需公开补齐恰好七个红块时排除等号所依赖的宿主归约，以及从更多红块中任选七个时所需的六点红团排除。局部等号分类及额外红叶点的论证已可复算。 |

能否实现任何这样的无单色帆染色，31、33 阶都仍待判定。27 阶构造和从 37 阶起的定理将阈值候选限制在 **31、33、37**。[构造](sail/UPPER.md) · [上界](sail/ORDER37.md)

## Literature and quantifiers

- Granath, Gyárfás, Hardee, Watson, and Wu identified the sail as an exceptional four-block configuration in their Ramsey classification. Gyárfás's survey asks whether two colors force a sail in all sufficiently large host systems. A positive answer determines the existence of a finite threshold. An exact numerical threshold is a further question. [2018 paper](https://doi.org/10.1002/jcd.21585) · [Survey, Question 2.8](https://real.mtak.hu/162708/1/ejc40.pdf)
- The reference repository's issue and merged proof give the qualitative result, a positive limiting lower density of $1/49$, and a packing consequence. Its counting method supplies the starting parity observation. The pointwise estimates, equality analysis at order 37, and integer contradiction give the stronger finite bound recorded here. [Issue](https://github.com/1337isnot1337/solved-conjectures/issues/813) · [Merged proof](https://github.com/1337isnot1337/solved-conjectures/pull/818)
- Füredi and Gyárfás, and then Ergemlidze, Győri, and Methuku, studied how many blocks one sail-free linear triple system can have. That is a different extremal parameter from the threshold for a two-coloring of the blocks of an arbitrary Steiner triple system. [Turán bound](https://arxiv.org/abs/1710.03042) · [Exact sail Turán numbers](https://arxiv.org/abs/2005.07918)
- The 27-point construction uses an established blocking set. The exact finite sail count and the proof of optimality within the specified projection class are the contributions analyzed here. Independent checks of the finite examples and quotient count are identified in the release. [Blocking-set classification](https://doi.org/10.1016/S0012-365X(99)00082-5) · [Affine count and scope](sail/UPPER.md)

The search compared these primary sources and queried combinations of `monochromatic sail`, `sail-free`, `3-fan`, `C15`, `Steiner triple system`, `27`, `37`, `affine`, `Ramsey multiplicity`, and `49/729`. It establishes specific precedents and a strict improvement over the cited repository bound. Priority relative to unindexed work, unpublished work, and sources outside the search remains undetermined.
