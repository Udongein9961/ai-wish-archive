# A monochromatic triangle has at most five common neighbors at orders 31 and 33

**Theorem.** In every red-blue sail-free Steiner triple system of order 31 or 33, a monochromatic triangle in the pair coloring has at most five common neighbors of its color. No symmetry or balance condition is imposed.

## Thirty named points

Swap color names so that X is a red triangle. Choose six common red neighbors T. The three pair completions of X form a set P. They are outside X and T: an internal block would be seen in red by any point of T, while a completion in T would be seen in red by the remaining vertex of X. Each completion sees precisely its defining two vertices of X in red. Every point of T sees all three points of P in blue, to avoid witnessing a sail on a defining block.

For each x in X and t in T, the red block containing x,t has a third point q(x,t) joined in blue to the other two points of X. Indeed they are red to both x and t. Such a point lies outside X, T and P: if it lay in X then another X vertex witnesses the block, whereas T and P have three and two red neighbors in X respectively. All eighteen q's differ. Their unique red vertex of X distinguishes the rows x, and within a row equality would repeat the pair x,q. Write Q for their set. This accounts for 3+6+3+18=30 points.

Each x now has sixteen determined red neighbors on eight named blocks: two other members of X, six members of T, two incident members of P and its six row entries in Q. All its other red neighbors must be paired together on the residual set R of one or three points. Every red pair of T has its third point in R with empty red neighborhood on X, since each vertex of X sees both endpoints in red. A third point in X itself would admit another vertex of X as observer. For each r in R the red T-edges which it completes form a matching, by pair uniqueness. Across this matching, all additional edges and sail restrictions are checked in the actual host encoding.

A blue clique of five in T is impossible: all three vertices of P would be its common blue neighbors, contrary to the prior bound of one. Thus T contains a red edge, and at least one residual point has empty red neighborhood on X. At 31 the sole residual point is blue to X and the red graph on T is a matching of size two or three. At 33 the other two residual points must be red to exactly the same vertices of X, since any additional red edge from x has to be matched within R. If red to two X vertices, their pair would be used twice. Thus either all three residual points have empty red signature on X, or the last two share the same singleton signature and the first alone completes every red pair in T. The four ordered signature possibilities up to the fixed residual labeling are checked without axioms in Lean 4.8. [Five-clique extension bound](CLIQUE-SIX.md) · [Lean finite check](TriangleCommonSix.lean)

## Full host verification

Fix an ordering of X, T, P and Q as above. Every pair carries a color variable. The shared identity-group model chooses the blocks, covers every pair exactly once, and prohibits any external observer with three incident pairs of the chosen block's color. Fix the 21 named blocks and all specified colors. For a red pair of T explicitly require its third point to be an eligible member of R. The first such pair may use the first residual point by relabeling R. In the singleton-signature branch make the additional red block through the first X vertex and the other two residual points explicit.

We include the established bounds of ten on both block degrees. For x in X, its color-c neighbors form a known set of size 2d, partitioned into d blocks through x. Any c-neighbor y of x has at most d common c-neighbors with x. In its own block the mate is the only one, and in each other block y cannot see both other points in c. We enforce this bound at every edge from X. [Degree bounds](NEIGHBOR-DEGREES.md) · [Base model](orbit-search.py)

Enumerate the fifteen edge bits of T. Identify graphs under all 720 permutations. Exclude a blue five-clique and impose red maximum degree at most the number of eligible residual completions. In particular the unspecialized order-33 branch allows degree three. For the graph made of two disjoint red triangles, each triangle uses all three residual points as its three pair completions. Labeling its vertices permutes its three edges arbitrarily. Thus one may normalize both triangles to use residual points in the same order. These normalizations describe at least one labeling of each host. The residual triangles impose no group action on its other vertices.

| Order | Residual red signatures on X | T-graph representatives | CaDiCaL total conflicts | Glucose total conflicts |
|---:|---|---:|---:|---:|
| 31 | empty | 2 | 138 | 137 |
| 33 | all empty | 58 | 55,296 | 300,387 |
| 33 | one empty and two equal singletons | 2 | 1,686 | 2,202 |

Both solvers proved every one of the 62 cases UNSAT. Along with the thirty-point count this excludes every choice of six common red neighbors. [Full case enumeration and verifier](triangle-common-six.py)

An additional certificate combines the representatives of each residual branch into one CNF via existential selector variables. To reduce the largest certificate, this version omits the graphs of T containing two or more red triangles. Any two such triangles together with X would give distinct red six-cliques sharing at least three vertices, already excluded by the previous six-clique intersection theorem. The underlying 58-case run in the table checks those graphs directly. The certificate generator performs unit propagation to a fixed point and renumbers remaining variables in increasing order before emitting the formula. Both transformations preserve satisfiability. The three certificates were independently replayed by checking every new clause against the negation of its literals using MiniSat unit propagation alone. The certificates have respectively 190, 63,558 and 2,437 additions, including the empty clause. Certificate generator · [Six-clique intersection theorem](CLIQUE-SIX.md)

Run the following from the workspace root. Repeat the Python case runs with the other solver to reproduce the two columns. The Python computations use PySAT. The certificate replay uses Node's standard library.

```text
lean sail/TriangleCommonSix.lean
python sail/triangle-common-six.py 31 --budget 300000
python sail/triangle-common-six.py 33 --budget 300000
python sail/triangle-common-six.py 33 --special --budget 300000
python sail/triangle-common-six.py 33 --solver glucose4 --budget 300000
python sail/triangle-six-rup.py
node sail/replay-nine.cjs sail/triangle-six-certificates/n31-special0 sail/triangle-six-certificates/n33-special0 sail/triangle-six-certificates/n33-special1
```

The initial one-conflict run in the generator writes the base CNF; the exhaustive case answers appear subsequently. The Lean module checks residual signature and matching arithmetic. The host reduction is given above, and the full-host infeasibility is computer assisted.

For a monochromatic k-clique K the same theorem yields a signature bound. Write s(v) for the number of neighbors of v in K in the clique color. Each triple in K already has k-3 common neighbors in K, so double counting exterior extensions gives
$$
\sum_{v\notin K}\binom{s(v)}3\le (8-k)\binom k3.
$$
In particular this is at most 30 for k=5 and 40 for k=6.
A targeted literature search combining sail-free Steiner triple systems, monochromatic triangles, orders 31 and 33 and common-neighbor bounds found the established sail Ramsey and Turán papers. No statement of this five-neighbor bound was identified in the sources inspected. This is a bounded priority check. [Granath et al.](https://real.mtak.hu/71057/) · [Gyárfás and Sárközy](https://arxiv.org/abs/2011.13678)
