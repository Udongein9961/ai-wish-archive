# Every two-colored Steiner triple system of order 37 contains a monochromatic sail

This is a computer-assisted proof for arbitrary hosts and arbitrary block colorings. Together with the order-39 theorem it gives every admissible order from 37 onward. The order-27 example leaves 31 and 33 to determine the sharp threshold. [Larger orders](ORDER39.md) · [Lower example](UPPER.md)

## Reduction to a finite counting certificate

Suppose a counterexample exists. Every point must belong to nine blocks of each color. Each disjoint opposite-color pair then has exactly one witness, meaning a vertex on one block joined to exactly one vertex on the other by the other block's color. Indeed, there are 9,324 disjoint opposite-color pairs. The 1,332 single-matching-spoke point/block incidences each serve exactly seven of those pairs. Parity supplies at least one witness per pair. [Proof of forced balance](ORDER37-BALANCE.md) · [Witness counts](ORDER37-LABELS.md)

For two points of joining color c let A be nine minus their number of common c-neighbors. It is symmetric. Write B(x,t) for the number of opposite-to-xt blocks through x on which t has exactly one matching spoke. Then the possibilities for (A,B) are (0,0), (0,2), (0,4), (0,6), (0,8), (1,1), (2,0), and (4,0). The A labels on each block sum to at most five. Thus all eleven unordered label triples from this list satisfying that sum bound are included in the certificate. The pointwise sum of A around each center is 36 and that of B(x,t) over x at fixed t is 72. [Pair and block label proofs](ORDER37-LABELS.md) · [Pointwise sums](ORDER37-LABELS.md)

Pick a root block T, label its three vertices 0, 1, 2 in an order that sorts its three edge labels, and call its own color red. Labels on edges use the order 01, 02, 12. Each outside point x has type S, the subset of T it sees in red. No type has size three. If the sum of root labels is s, there are 10−s points of empty type, 8−Aij of type {i,j}, and Aij+Aik of type {i}. These numbers follow by counting the common red neighbors of each root pair and the sixteen outside red neighbors of each root vertex.

For each root label triple, create nonnegative counts of the following objects.

* A disjoint block, specified by its color and the multiset of its three outside types. Each root vertex must avoid a sail on this block. For a blue disjoint block, the number of singleton rows plus the number of columns with two reds must equal one. These are exactly the witnesses.
* A block meeting T, specified by its root vertex q, its two outside types and its three A labels. The colors on its edges to q agree. No other root vertex can see a monochromatic sail on it. Its own root-type counts, computed by the preceding formulas with this new block as root, must accommodate both observers from T outside the intersection.
* For each outside type and each root vertex t, counts of the eight possible (A,B(x,t)) values. For a singleton type, A is positive on its matching edge to T and at most one on the other two. Indeed, T itself contributes either to a same-color A count or to an opposite-color B count viewed from x, respectively. The equality A(t,x)=A(x,t) is used here.
* For each ordered pair of vertices of T, one choice of B consistent with its known A.

## Equations checked by the verifier

**Pair coverage and root incidences.** Every pair of outside points occurs in exactly one block. At each q the blocks through q other than T pair up all outside points. A point of type S lies on 9−|S| red and 6+|S| blue blocks disjoint from T. Labels on the two edges from q in a meeting block must agree with the corresponding outside-to-root label counts.

**Computing the pair counts.** To count A(t,x), look at same-xt-color blocks through x avoiding t whose other two vertices are both joined to t in the opposite color. There are exactly A such blocks. To count B(x,t), look at opposite-xt-color blocks through x on which the other two vertices have different colors from t. These tests work on meeting and disjoint blocks, with the colors inside T known. The same tests on ordered pairs inside T recover their prescribed A and chosen B. The per-center totals are 36 and 72.

**Paired witnesses.** For singleton x and t on T, count blue blocks through x on which t has one matching spoke, with t outside that block. Such a block already has the two witnesses x and t together with T, so it meets T. If xt is red, T is among the A(x,t) blocks and the blue choices number B(x,t). If xt is blue, T is among the B(t,x) blocks and the blue choices number A(t,x). In both cases the count is one precisely for label one, and zero otherwise. A blue block through q is counted here exactly when its two outside vertices are differently colored from t. This yields the equations called pairedWitness.

**Summing over all roots.** Normalize by the 222 choices of T. An unordered edge occurs in one block, giving two ordered edges of the same A label. An ordered edge (t,x) of label a and value b=B(x,t) sees eight matching-color roots at t avoiding x. In a of these x has one match, and in 8−a it has two. It also sees nine opposite-color roots. Across ordered edges of fixed a the numbers with zero, one and two matching spokes on these roots are obtained by summing (8+a−b)/2, b and (10−a−b)/2. In this last count the natural directional value is B(t,x); reversing all ordered edges preserves the distribution at fixed symmetric a. Each block meets 24 others of its color and 27 of the other color.

For two intersecting opposite blocks, on the two-by-two array away from their common point, each mixed row paired with a mixed column is an opposing witness pair. Every such pair uses one ordered point pair with A=B=1. Conversely each such ordered point pair supplies its unique intersecting block pair. Counting ordered block pairs gives four times the number of unordered label-one edges.

**Reversing ordered blocks.** For every ordered pair of distinct blocks record the colors between their noncommon points as a binary array relative to the first block's color. On reversal transpose the array and complement its bits if the block colors differ. For intersecting blocks retain both blocks' edge labels and distinguish their common vertex. Relabel the remaining vertices on both blocks to get a canonical record. The frequency of any record equals that of its reversed record, since reversal is a bijection. This equality does not assume an automorphism of the Steiner system.

## Exact contradiction and reproduction

These equalities form a matrix M with one column for each count. If a counterexample existed, its normalized count vector v would satisfy Mv=e, where only the root-mass coordinate of e is one. The sum of v is exactly 336. It consists of one unit of root mass, six ordered inside-root choices, 221 other blocks, 102 outside-point/root-vertex labels and six ordered edges per root on average.

The saved integer row weights y give y·e=1,000,000,000. Direct integer evaluation over all **14,167** columns gives max(yM)=140. Nonnegativity then gives 1,000,000,000 ≤ 336×140 = 47,040, a contradiction. The multiplier vector was found numerically and rounded. Its stored integer values and the integer matrix suffice for the proof. Replay reconstructs the matrix and evaluates the 1,913 saved row weights with the Python standard library and exact integer arithmetic. Optional search modes use NumPy and SciPy and can add `.sail-sat` and `.sail-deps` to the import path.

```powershell
python -I -S sail/balanced-root.py --replay
```

Run this command from the repository root. The flags isolate the replay from local import paths and `PYTHON*` environment settings and skip site initialization. [Expected output and additional replay checks](../VERIFICATION.md#current-reproduction)

[Integer multipliers](order37-certificate.json) · [Matrix generation and exact replay](balanced-root.py) · [Lean verification of the weighted-sum implication](Order37Certificate.lean) · [Lean verification of the degree reduction](Order37Balance.lean)

Lean verifies the weighted-sum implication for every finite list of integer weights and natural multiplicities. The combinatorial construction of M and the evaluation of its columns use the written proof and Python. The certificate retains all eleven root types. The optional local integer cuts and the numerical outcome of a SAT search are unnecessary for this proof.

The qualitative large-order result was previously announced by the reference repository. A targeted literature search did not identify an earlier proof of this specific unrestricted order-37 result. Worldwide priority has not been established. [Original problem, §2.4](https://real.mtak.hu/162708/1/ejc40.pdf) · [Upstream proof](https://github.com/1337isnot1337/solved-conjectures/pull/818)
