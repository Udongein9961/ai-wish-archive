# Blue blocks outside a red six-clique of maximum root degree seven

**In a sail-free two-colored Steiner triple system of order 33, every red six-clique contains a vertex of red block degree at least eight.** The conclusion holds for either color and allows arbitrary hosts. There can be at most four vertices of red block degree six, by the oriented degree profiles. Suppose toward a contradiction that the maximum red degree in the clique is seven. The proof first forces all six degrees to equal seven and all twelve free signatures to have size at most three. A finite family of blue-block and rooted red-block projections then excludes the remaining case.

The order-33 degree bound restricts all red degrees to \(6,7,8,9,10\). The fifteen red pairs in \(K\) have distinct completing points outside \(K\); denote the point on the pair \(A\) by \(p_A\). It is red to precisely the two vertices of \(A\). Call the twelve other points free. For any outside point \(v\) let \(S_v\subset K\) be its red neighbors in the clique. The input catalog gives 59,623 multisets of twelve free signatures covering the branch under consideration. [Catalog](six-general-33-max7.json) · [Clique and degree bounds](CLIQUE-SIX-EDGE.md) · [Oriented degree profiles](neighbor-types-33.json)

### A four-element signature is impossible

No outside point can see five or six clique vertices in red, by uniqueness of the extension of any red five-clique to a six-clique. Suppose a free point \(v\) has a four-element signature \(S\). It is blue to the six points \(p_A\) for pairs \(A\subset S\), since it would otherwise center a red sail. At most two of those six blue pairs can be completed at a clique vertex: the completing vertex must be in \(K\setminus S\), and its pair with \(v\) is unique. A blue block entirely outside \(K\) has its three signatures covering \(K\), since an uncovered clique vertex would center a blue sail. Thus the other completions must see *both* vertices \(a,b\) of \(K\setminus S\) in red. The six blue pairs require distinct completing points; none of their six private endpoints can cover the missing pair.

The red codegree of \(a,b\) is at most seven, the red block degree bound at either endpoint. Four other clique vertices and \(p_{ab}\) already contribute five. There are therefore at most three possible exterior completions, counting \(p_{ab}\) itself, but at least four are required. This proves the signature bound without enumeration.

There is also a restriction on repeated signatures. If two free points \(x,y\) have the same signature \(S\) of size two or three, their pair is red. For each pair \(A\subseteq S\), the edge \(xp_A\) is blue. An exterior completion must see every root in \(K\setminus S\) in red. For \(|S|=2\) there is no such point by the four-signature bound. For \(|S|=3\) it must be a free point of signature exactly \(K\setminus S\). There are at most two of these, since any pair of roots in the complement already has five fixed red common neighbors. Each of these possible completions can serve at most once, while the three-element signature requires three distinct pairs \(xp_A\). In either case some \(xp_A\) is therefore completed at a root \(k\notin S\). The point \(y\) sees both \(k\) and \(p_A\) in blue. If it also saw \(x\) in blue it would center a blue sail on that block.

### Matching and root coverage

If \(r_v\) is the red block degree, exactly \(6-|S_v|\) of the blue blocks at \(v\) contain a clique vertex. Distinct such vertices give distinct blocks, since each clique pair is red. Thus the number of blue blocks at \(v\) wholly outside \(K\) is \(b_v=10+|S_v|-r_v\). Their total \(B\) is \(80+\sum_{u\in K}r_u-\sum_vr_v/3\), where the last sum includes every host vertex. This follows by subtracting the \(\sum_{u\in K}(16-r_u)\) blue blocks meeting the clique from the total \(176-\sum_vr_v/3\).

Enumerate triples on the 27 outside vertices whose signatures cover \(K\). Drop an all-free triple if all three signatures contain the same pair \(A\): the private point \(p_A\) would see all three in blue. At a root \(k\) the two or four free red neighbors form a matching in its red blocks. The signatures of the endpoints of a matched edge intersect at just \(k\), to avoid a red sail based at another root. If only one matching survives that test, drop blue triples containing any of its mandatory red edges. For any actual exterior blue blocks through \(v\), the other pairs form a matching in the remaining candidate graph at \(v\). This bounds \(b_v\) from above and hence gives an integral floor on \(r_v\). The matching recursion branches on a vertex of least positive degree; when this degree is one, some maximum matching uses its unique edge, by replacing the edge at its neighbor if necessary.

For any \(Q\subseteq K\) every entirely exterior blue block covers every member of \(Q\). Counting with multiplicity yields

\[
\sum_{v\notin K}|S_v\cap Q|\,(10+|S_v|-r_v)\;\ge\;|Q|B .
\]

For each oriented degree profile compatible with the root degrees, maximize the left side separately for each of the 63 nonempty subsets. In increasing order of available degrees, assign a degree to a remaining vertex with eligible floor and largest weight \(|S_v\cap Q|\). An exchange with any smaller weight receiving that degree and a larger weight receiving a later degree proves optimality. The test uses integers throughout.

| Number of seven-degree roots | Input | After matching and root coverage | Also enforcing signature size at most three |
|---:|---:|---:|---:|
| 2 | 1,271 | 0 | 0 |
| 3 | 4,451 | 0 | 0 |
| 4 | 12,312 | 114 | 12 |
| 5 | 22,055 | 4,573 | 1,481 |
| 6 | 19,534 | 18,436 | 9,160 |

### Fractional packing and exact rejection

The [second verifier](six-seven-blue-lp.py) projects all blue blocks onto the 27 outside vertices. It has variables for candidate entirely exterior blue triples and for blue blocks meeting one of the six roots. The latter pair all its outside blue neighbors. Every outside pair occurs at most once; the private-free pairs \(p_Av\) with \(A\subseteq S_v\) must occur exactly once. Local red degrees are selected between six and ten and their populations lie in the convex hull of the admissible oriented profiles after deleting the six known degrees. The exterior triple counts at each point must equal \(b_v\).

For a blue root pair \(kv\), its common blue neighbor count is the number of blue edges from \(v\) to other outside points whose signatures omit \(k\). It cannot exceed either blue block degree. For a red \(kv\) its red codegree equals \(|S_v|-1\) plus the number of red edges to other outside points whose signatures contain \(k\); this cannot exceed either red block degree. These inequalities follow since every block at one joining-color endpoint contributes at most one common neighbor without forming a sail.

Write the resulting integer rows as \(A z\le h\) with \(z\ge0\). In a host the mass of all variables is at most \(176+27+1=204\): each chosen blue block is counted once, together with one degree choice at each outside point and one profile. For each exclusion the verifier checks an integral multiplier \(y\ge0\) and the strict separation \(204\min(0,\min_j(yA)_j)>yh\). Rounding or solver status alone is never counted. All 114 four-seven-root survivors of the first numerical table, including the twelve remaining after the four-signature argument, were excluded in this manner. [Integer duals](six-seven-blue-four-lp.json)

```sh
node sail/six-seven-blue.cjs sail/six-seven-blue-survivors-r.json sail/six-seven-small.json
python sail/six-seven-blue-lp.py --replay sail/six-seven-blue-four-lp.json
```

This first stage reaches the cases with five or six degree-seven roots. The catalog and population data are inputs from preceding finite arguments, and the computations here are external to Lean.

For the five-degree-seven case, the same relaxation supplied integer separations for 1,224 of the 1,481 small-signature survivors. The other 257 passed this relaxation. Independent rereading and exact arithmetic replay verified both certificate shards, with 625 and 599 separations. [Even shard](six-seven-five-0.jsonl.gz) · [Odd shard](six-seven-five-1.jsonl.gz)

```sh
python sail/six-seven-blue-lp.py --replay sail/six-seven-five-0.jsonl.gz
python sail/six-seven-blue-lp.py --replay sail/six-seven-five-1.jsonl.gz
```

### Finishing the five-degree-seven case

Mark a variable for each possible free-free edge of a red matching at each root \(k\). These variables pair all its free red neighbors, and any marked edge \(xy\) precludes a blue block on that edge. Each outside point red to \(k\), other than \(x,y\), must see at least one of \(x,y\) in blue whenever this matching edge is used. For a potential blue block with a potential exterior center already known blue to all but one of its vertices, selecting the block forces the remaining spoke red. If every spoke is known blue, the block cannot be selected. The root red matchings have total mass at most twelve, so the strengthened separation uses mass 216. This excludes 252 of the 257 remaining signatures with degree pattern \(6,7,7,7,7,7\). [127 integer duals](six-seven-five-star-0.jsonl.gz) · [125 integer duals](six-seven-five-star-1.jsonl.gz)

For the five remaining signatures, give every candidate blue block a Boolean variable. The selected root blue blocks must form a matching covering all the blue neighbors of that root. An exterior pair is blue exactly when it belongs to a selected block, and it belongs to at most one. The 15 prescribed red blocks on clique pairs force the private–free blue adjacencies above. Each free-side matching edge at a root selects a red block. Enforce the no-sail condition on each marked red block and each possible blue block for every possible exterior center. Root centers of exterior blue blocks are handled by the covering-signature condition. The blue degree of an outside point \(v\) is between six and ten, hence its number of blue neighbors outside \(K\) is between \(6+|S_v|\) and \(14+|S_v|\). Enforce the red or blue codegree bound for every colored root–outside pair at the root endpoint. No exterior red block variables are needed.

Glucose 4 produced an unsatisfiability proof in each of the five cases. A second solver checks each added clause by reverse unit propagation on the regenerated formula. The five proofs contain 892, 1,061, 1,265, 277 and 277 additions, respectively. This excludes the final five cases, so a degree-six vertex cannot lie in the clique under the stated maximum. [Blue-block projection](six-seven-blue-cnf.py) · [Five case indices](six-seven-five-stars-open.json) · [RUP archive](six-seven-five-blue-rup.jsonl.gz)

```sh
python sail/six-seven-blue-lp.py --red-stars --replay sail/six-seven-five-star-0.jsonl.gz
python sail/six-seven-blue-lp.py --red-stars --replay sail/six-seven-five-star-1.jsonl.gz
python sail/six-seven-blue-cnf.py --input sail/six-seven-five-stars-open.json --book sail/six-seven-five-blue-rup.jsonl.gz --replay
python sail/six-seven-ledger.py
python sail/six-seven-blue-cnf.py --control
```

The ledger checks the identities of the case indices at every stage, including the split between the two data shards. The order-27 positive control chooses a four-clique of each color in the explicit sail-free design. It fixes every pair-color, included blue-block and marked red-block variable to the design's data, leaving only auxiliary cardinality variables free. Both formulas are satisfiable. [Coverage ledger](six-seven-ledger.py) · [Order-27 witness](nine-certificates/n27-r3-b0000-f0/blocks.json)

When all six root degrees equal seven, the twelve free signatures have total size 24. In particular, if all sizes were two, every exterior blue block would partition the six roots into its three disjoint two-element signatures. The original 59,623-entry catalog contains exactly thirteen all-two signatures. The same Boolean projection excludes all thirteen by independently checked reverse unit propagation. Consequently some free signature has size three and another has size at most one. Thirteen indices · Thirteen proofs

The [Lean module](SixSevenBlue.lean) verifies the arithmetic bounds for four-element and repeated three-element signatures, the exterior incidence and block totals, the weighted root-coverage count by induction, and the two endpoint codegree transformations. It compiles with Lean 4.8. The geometric reductions and SAT and LP certificates have their separate verification paths above.

The original catalog also has exactly 111 states in which all six root degrees are seven, the signature size is at most three, and exactly one free signature has size three. All 111 finite projections admit checked RUP refutations. Together with the thirteen uniform cases this requires at least two free vertices with three-element signatures. The size counts obey \(f_3=f_1+2f_0\), since the twelve sizes sum to 24. 111 indices · 111 proofs

### Grouping six-root cases by five visible roots

Suppose all root degrees are seven. Delete one of the six signature coordinates and permute the five surviving root labels. There are 367 five-column patterns whose assigned groups partition all 9,160 surviving indices. For every assigned index, the verifier enumerates coordinate permutations and explicitly checks that one of its six deletions belongs to the claimed pattern's orbit. The greedy procedure only chooses a small cover. Exhaustiveness follows from the membership and partition checks. Pattern construction · [Assigned groups](six-seven-five-projection.json) · Independent membership verification

Write \(u\) for the hidden sixth root. Relative to the visible five-clique, its ten private points are the mates of pairs of visible roots. The eighteen remaining points consist of five singleton-signature points \(a_i=p_{iu}\), the full-signature point \(u\), and the twelve points with the specified five-column signatures. Use the five-root version of the blue projection and prescribe the five marked red blocks \(i,u,a_i\). Since \(u\) has red degree seven and is red to all five visible roots, it has exactly eighteen blue outside neighbors. Each remaining red block through \(u\) has as its other points two of the twelve free vertices. Their visible signatures must be disjoint, since otherwise a visible root would center a red sail. Select a red matching on those free vertices whose edges to \(u\) are red. For each selected red block forbid a red exterior center. Each outside pair supports at most one marked red block across all root matchings. If a free signature already has size three on the visible roots, its edge to \(u\) must be blue by the four-signature theorem.

Any real configuration with that five-column pattern yields a satisfying assignment. A single RUP refutation thus excludes every six-column case assigned to this pattern. The same hidden-root encoding accepts the known 27-point design when applied to monochromatic four-cliques with their actual point degrees. Each original pair and block variable is fixed to the design during this control. Grouped formula and replay

```sh
node sail/six-seven-five-projection.cjs sail/six-seven-five-projection.json
python sail/six-seven-six-status.py --check-views
python sail/six-seven-blue-cnf.py --hidden-control
```

### Complete certificate

Each original six-column case admits either the five-column projection above or a direct six-column projection. For a few projections add the full red matching through the private point completing the first two visible roots. A putative host selects the true red blocks at this point. They are compatible with the existing root stars, require red pairs, and forbid every red exterior center. Also use the endpoint's own red or blue degree to bound the corresponding root–exterior codegree. These optional constraints apply to arbitrary hosts. The two transformations into integer sums of pair indicators appear in the Lean module. The 27-point control accepts this strengthening with the true point and block variables fixed.

The frozen archive contains **498 RUP proofs and 1,969,301 checked additions**. Its verifier regenerates each formula, checks every clause by reverse unit propagation, and recomputes all group memberships. The covered sets are pairwise disjoint and their union is precisely the 9,160 six-root case indices. Together with the coverage ledger for fewer degree-seven roots this eliminates every input state. The four-root exploratory projection was unnecessary for this certificate. Frozen proof archive · [Standalone replay and assignment checks](six-seven-final.py)

A second complete replay checked 584,981, 427,436, 427,407 and 529,477 additions in the four residue classes of the frozen proof order. The archive has SHA-256 `b836d70583c14315e10eb97e5a9f738fe945a830bc1ee72fac92e6b672cfe624`. The 498 records comprise 289 five-root projections, three five-root projections with the additional red star, and 206 individual six-root projections.

```sh
python sail/six-seven-ledger.py
python sail/six-seven-final.py --replay sail/six-seven-complete.jsonl.gz
```
