# A quantitative refinement for monochromatic sails

For any Steiner triple system on n > 7 points with blocks colored red or blue, let L be the number of monochromatic sails. A sail consists of a transversal block T and three distinct spokes joining its vertices to a common point p outside T. Write D for the sum over points of the squared difference between their numbers of red and blue neighbors, with a pair colored by its unique block.

**Refinement.**

$$288(n-7)L\ \ge\ n(n-1)(n^2-82n+513)+(35n-243)D.$$

Thus every admissible order from 79 onward has a monochromatic sail (the quadratic is positive and increasing for n ≥ 76). The inequality alone gives a limiting lower density of 1/48. A second estimate below gives the stronger liminf bound $3/[2(19+\sqrt{397})]$. The underlying parity argument and qualitative two-color theorem are due to the reference repository, whose stated bound gives 1/49. The improvement comes from keeping the exact imbalance term and restricting the charging multiplicity. [Preceding proof](https://github.com/1337isnot1337/solved-conjectures/blob/550d7b9303db37eccd2f22582a8c7383d94d65ab/results/steiner-triple-system-sail/PROOF.md)

**Proof.** Denote by j the number of spokes matching T for each pair (p,T). Put S = # {j=1}. Let h=n−1, and write d_R, d_B for the two neighbor degrees at a point. The number of mixed triples of spokes, summed over centers, is M=Σd_R d_B/2 because each mixed block contributes exactly two opposite-color neighbor pairs. The sum J of j over all (p,T) is Σ(d_R²+d_B²)/2−nh, by choosing a vertex of T and a spoke of the same color there and excluding the block of that spoke. Direct enumeration of j gives J=2M−S+3L. Hence S=3L+nh−D/2.

Let R and B count the two block colors. The number I of intersecting opposite-color block pairs equals Σd_R d_B/4=(nh²−D)/16. For each disjoint red and blue block pair, the 3×3 array of induced pair colors has a row with odd red count or a column with odd blue count. Otherwise the total red count is even by rows and odd by columns. This supplies a point–block pair (p,T) with odd j, choosing rows indexed by vertices of the blue block. Conversely, for each such (p,T), another block through p disjoint from T can be chosen in at most h/2−3=(n−7)/2 ways. The blocks from p to the three vertices of T are distinct because only T contains a pair from T. Thus

$$ RB\le (nh^2-D)/16+(n-7)(4L+nh-D/2)/2. $$

Each block contributes six to its color's neighbor-degree sum. Thus 6(R−B)=Σ(d_R−d_B), and R+B=nh/6. By Cauchy–Schwarz,

$$ RB\ge (n^2h^2-nD)/144. $$

Multiplying the last two bounds by 144 and eliminating RB yields the stated inequality. The total number of sails counts all (p,T), because in each sail the common point is its unique degree-three vertex. This proves the density bound.

**A stronger density bound.** Write $U_p$ for the number of odd pairs with center $p$, and $U=S+L=4L+nh-D/2$. Put $H=h(n-3)/6$, the number of blocks avoiding a fixed point. If $\Delta_p=d_R(p)-d_B(p)$, either color has at most $(h+|\Delta_p|)/4$ blocks through $p$. Counting disjoint opposite-color pairs using this bound and applying Cauchy–Schwarz gives

$$4(RB-I)\le hU+\sum_p U_p |\Delta_p|\le hU+\sqrt{H U D},$$

since $0\le U_p\le H$ and $\sum_p U_p^2\le HU$. Divide by $n^4$ along any sequence of orders tending to infinity, passing to a subsequence on which $L/n^3\to l$ and $D/n^3\to d$. Both sequences are bounded, so a subsequence realizing the density liminf can be chosen this way. Here $I=O(n^3)$, $U/n^3\to 4l-d/2$, and $H/n^2\to 1/6$. The lower bound on $RB$ above gives

$$1/144\le l-17d/144+\tfrac14\sqrt{(4l-d/2)d/6}.$$

We have $l>0$ by the first bound. Set $y=d/(4l)-1$, which lies in $[-1,1]$ since $U\ge0$. Dividing the right side by $l$ gives

$$\frac{19}{36}-\frac{17}{36}y+\frac{1}{\sqrt{12}}\sqrt{1-y^2}\le\frac{19+\sqrt{397}}{36}.$$

The inequality is the Cauchy–Schwarz bound on a scalar product with the unit vector $(y,\sqrt{1-y^2})$. Consequently the limiting lower density is at least $6l\ge 3/[2(19+\sqrt{397})]$, approximately 0.0385. This argument uses only the aggregate imbalance and the bound on the number of admissible transversals at a point; it leaves open how small the density can actually be.

**Status and scope.** The general finite and asymptotic bounds have written proofs. Optimality is open in this note. A bounded primary-literature search on 26 November 2026 combined sail, fan, C15, “monochromatic sails”, Ramsey multiplicity, supersaturation, block-colouring and Steiner triple system. We compared the original question, Gyárfás’s survey and Sárközy’s asymmetric theorem, as well as the reference repository’s explicit density bound. The sources inspected did not establish an earlier copy of the quantitative improvements. Global priority remains undetermined. [Original question](https://doi.org/10.1002/jcd.21585) · [Survey, §2.4](https://real.mtak.hu/162708/1/ejc40.pdf) · [Sárközy, Theorem 1.4](https://web.cs.wpi.edu/~gsarkozy/Cikkek/98.pdf)

**Verification.** Run `node sail/check.cjs` from the workspace for 4,272 finite checks, including the exact weighted charging inequality. Run `lean sail/Bounds.lean` with Lean 4.8.0 for the integer elimination step from the two finite incidence inequalities. The compilation succeeded under commit df668f00e6c0, with SHA-256 e313504a8d90226d98087171c88b582d17beaadb8128b0494575df5ee94031b4 for the file. `#print axioms Sail.eliminate` reported propext, Classical.choice and Quot.sound. The incidence hypotheses and asymptotic argument are covered by the written proof only.

The later pointwise argument guarantees a monochromatic sail for every admissible order at least 39. [Order bound](ORDER39.md)
