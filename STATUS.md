# Research status and provenance

Snapshot dated 28 November 2026. The investigation of orders 31 and 33 is paused. The unrestricted threshold remains 31, 33, or 37.

## Orders 31 and 33

A counterexample at order 31 must have red block degree seven or eight at at least 26 points. The remaining points must have degree six or nine. The necessary-condition calculations leave at most 44 degree distributions up to exchanging colors. At order 33 the only possible red degrees are seven, eight, and nine, and at least three points must have degree different from eight. The corresponding upper bound is 26 distributions. Each distribution specifies only how many points have each degree. Its survival leaves the existence of a system and coloring with those degrees undecided.

At either order, suppose the red–blue coloring contains no monochromatic sail. For any seven red blocks through a common point, their other fourteen points contain at most sixteen blue blocks. For any eight red blocks through a common point, their other sixteen points contain at most twenty-three blue blocks. Both bounds apply even when the center lies on additional red blocks. The source project contains the associated enumerations and certificates. This release archives the primary upper and lower bounds and their reproduction files.

## Literature and quantifiers

- Granath, Gyárfás, Hardee, Watson, and Wu identified the sail as an exceptional four-block configuration in their Ramsey classification. Gyárfás's survey asks whether two colors force a sail in all sufficiently large host systems. A positive answer determines the existence of a finite threshold. An exact numerical threshold is a further question. [2018 paper](https://doi.org/10.1002/jcd.21585) · [Survey, Question 2.8](https://real.mtak.hu/162708/1/ejc40.pdf)
- The reference repository's issue and merged proof give the qualitative result, a positive limiting lower density of $1/49$, and a packing consequence. Its counting method supplies the starting parity observation. The pointwise estimates, equality analysis at order 37, and integer contradiction give the stronger finite bound recorded here. [Issue](https://github.com/1337isnot1337/solved-conjectures/issues/813) · [Merged proof](https://github.com/1337isnot1337/solved-conjectures/pull/818)
- Füredi and Gyárfás, and then Ergemlidze, Győri, and Methuku, studied how many blocks one sail-free linear triple system can have. That is a different extremal parameter from the threshold for a two-coloring of the blocks of an arbitrary Steiner triple system. [Turán bound](https://arxiv.org/abs/1710.03042) · [Exact sail Turán numbers](https://arxiv.org/abs/2005.07918)
- The 27-point construction uses an established blocking set. The exact finite sail count and the proof of optimality within the specified projection class are the contributions analyzed here. Independent checks of the finite examples and quotient count are identified in the release. [Blocking-set classification](https://doi.org/10.1016/S0012-365X(99)00082-5) · [Affine count and scope](sail/UPPER.md)

The search compared these primary sources and queried combinations of `monochromatic sail`, `sail-free`, `3-fan`, `C15`, `Steiner triple system`, `27`, `37`, `affine`, `Ramsey multiplicity`, and `49/729`. It establishes specific precedents and a strict improvement over the cited repository bound. Priority relative to unindexed work, unpublished work, and sources outside the search remains undetermined.
