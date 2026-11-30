# Independent audit of the eight-pair profit bound

The audited claim concerns a hypothetical sail-free two-coloring of an STS(33). At a point of own-color block degree eight, let $X$ be the sixteen own-color neighbors, $d$ the number of missing edges from the pairwise perfect matchings on its eight root blocks, and $U$ the number of opposite-color blocks inside $X$. The bound is $U-d\le 11$. The proof uses the geometric and population inputs listed below.

## Populations and the balanced-side deficit

The signed population certificates use all 1,120 candidates at the first step. The first allowed restrictions are the published absolute internal opposite block bounds of sixteen on a seven-pair side and twenty-three on an eight-pair side. The unchanged exact-integer replayer checks the block-count screen with `--block-counts-only` on eight shards. For the three refinements it takes each of the same 140 surviving profiles as input. The refinements use `--eight-minimum-deficit 1` or `2` on two shards each and `--eight-minimum-deficit 3` on four shards. The three refinements are applied only after establishing the respective deficit.

| Assumption for the next exclusion | Retained profiles | Historical proof input | Historical size |
| --- | ---: | --- | ---: |
| Absolute block-count bounds | 140 | `maximum-eight-high-profit33.json` | 143 |
| Also $d\ge 1$ at every balanced side | 139 | `maximum-eight-high-profit33.json` | 143 |
| Also $d\ge 2$ at every balanced side | 138 | `maximum-eight-perfect-cut33.json` | 142 |
| Also $d\ge 3$ at every balanced side | 137 | `maximum-eight-three-deficit33.json` | 140 |

The audit compares the sets before color reversal by checking exact profile keys. Each set is included in the indicated historical input and each new set is a proper subset of the preceding one. The 139-profile set is also included in the 142-profile set and the 138-profile set in `maximum-eight-two-deficit33.json` (141 rows), the input to the loose two-deletion census. All four independently derived sets have at most four points of degree six or ten per color and $|D|\le18$ where $D=\sum_v(r_v-8)$.

For the block count, let $b_j$ count blue blocks meeting $X$ in $j$ points and let $A=\sum_{v\in X}(r_v-8)$. All blue blocks wholly outside $X$ contain the center, since the center sees all the other points outside $X$ in blue. Hence $b_0=8$. The total blue block count is $88-D/3$ and the blue incidence total on $X$ is $128-A$. Their difference is $b_2+2b_3-b_0=40-A+D/3$. The number of blue pairs within $X$ is $b_2+3b_3=56+d$, which gives $U=b_3=8+d+A-D/3$.

At deficit zero, the 243 signs give seven candidates after the endpoint-graph tests and two after counting internal blue blocks against the local packing bound. In each of these two signs at least eight leaves have graph degree options $\{8,10\}$. Some such leaf has degree eight by the global degree-ten count. Switching and permuting the distinguished pairs allows it to be the anchored leaf. At deficit one, the 44 markings give 176 marked pointed cases and eleven host formulas. The upper bound of eight internal blue blocks forces at most three degree-ten leaves because $U=9+A-D/3$, $D\le18$, and only the two endpoints of the deletion can have degree seven. This covers the branch selecting a degree-eight leaf among the four eligible leaves. At deficit two, 1,001 labeled candidates give 57 orbit representatives and 108 pointed degree cases. The degree-ten multiplicity cutoff follows from the same population bound. A leaf incident to $k$ deletions has degree at least $8-k$ because its common codegree with the center is $8-k$. At untouched leaves both degrees eight and nine use the atlas below. The relevant options at degree ten use the independent mate-lifting test. The 121 historical host replays total 269,636 RUP additions and five propagation contradictions.

## Endpoint atlas

The seven-point entries of `common-edge-graphs.json` are regenerated from the graph construction in `common-edge-forest.py`. In a host with pair codegree eight, the two endpoints have seven ordinary common neighbors after excluding their block mate. The red link at a vertex of their ordinary graph is contained in the common red neighborhood of a triangle. For a blue pair of ordinary vertices, their common blue link is contained in the common blue neighborhood of the blue triangle formed by those two vertices and the red block mate of the endpoints. The verified forests, maximum size five and independence number at most three justify both tests. The independence bound uses the three distinct mates of the triangle edges, which would all be opposite-colored to an independent four-set in the common neighborhood. This would give an opposite-color four-clique with three common neighbors. If any five ordinary vertices have zero red edges, adding the endpoints' block mate gives a blue six-clique. If they have at least eight red edges, adding the two endpoints gives nineteen red edges on seven vertices. These verified obstructions justify the five-point range. Adding just one endpoint or just their block mate to six ordinary points gives the six-point range. The seven-point range follows from the two-color seven-point bound directly.

A red edge between two ordinary neighbors must have an exterior red mate. Otherwise one of the endpoints would see a red block. It cannot share a mate with a spoke at either endpoint. The fourteen distinct spoke mates are outside the two endpoints, their mate, and their seven ordinary neighbors. When the endpoint degrees are $a,b$, they use an additional $2(a+b-16)$ red partners. Those sets are disjoint because the complete set of common neighbors has been prescribed, and none can serve as a mate to an ordinary red edge. Consequently the ordinary edge mates have at most $9-2(a+b-16)$ labels. A class sharing a label consists of vertex-disjoint edges. The endpoint of one edge cannot see both endpoints of another in red. Thus the exact incompatibility-graph coloring test is necessary. For $(10,8)$, its five labels leave 205 graphs. The terminal local projection sharpens that list to 159. If four ordinary neighbors have at least five edges, those four and the two endpoints form a six-set with at least fourteen edges and a degree-ten universal vertex, excluded by the established ten-degree restriction and no-six-clique theorem. The implemented check for an edge with two common neighbors is equivalent to existence of such a four-set.

| Endpoint degrees | Graphs after mate test | Shared propagation exclusions | Rebuilt more | Open in filter 3 |
| --- | ---: | ---: | ---: | ---: |
| (8,8) | 422 | 143 | 211 | 68 |
| (9,8) | 407 | 128 | 239 | 40 |

`check_eight_profit_chain.py` regenerates both canonical catalogs, tests the exact partition by the shared anchor tables, matches every grouped proof to its expected group and selector slice, checks the single direct case at diagram 64 and verifies that the rebuilt union is exactly the missing subset. The two coverage sets leave precisely the entries in `common-eight-star-filter3.json`, also contained in the earlier filter 2 used at deficit zero. The six repeated exclusions occur only in the (9,8) data. The 450 counts covered diagrams, since some traces prove a disjunction. All 18 grouped files and the diagram-64 direct trace passed fresh replay with 1,270,814 RUP additions including repeated exclusions. The two anchor tables also passed fresh propagation checks for all 271 excluded diagrams.

The shared propagation tables replay with `common-edge-anchors.py 7 A B sail/common-edge-anchors7-A-B.json --replay`. The grouped RUP data replay with `common-edge-aggregate.py 7 A B PATH --open-only --id-file TARGET --batch K --replay-present`. Use K of 12, 3 and 1 for the three waves and use the corresponding private `33-atlas-rebuild-targets.json`, `33-atlas-round2-targets.json` or `33-atlas-round3-targets.json`. All three commands can use the default slice for sparse shards. The direct 64 data replay with `common-edge-lifts.py 7 PATH --degrees 8 8 --ids 64 --anchor --maxwise --replay`. The private historical index identifies the exact archive names. The SAT subproblems use the independently justified codegree and geometric constraints, with no additional spoke or population flags.

## Terminal profit exclusion

All 243 switching classes are regenerated by the independent odd-triangle canonicalizer and their orbit masses sum to $2^{21}$. Every absent matching edge can support at most one actual blue block with nonzero deletion cost. All actual blue blocks of zero cost are edge-disjoint allowed triangles in the completed sign. Thus a host with $U-d\ge12$ gives at least twelve such triangles. Recomputing exact zero-cost packing maxima leaves 23 signs. The historical tuple table starts at profit nine and contains 6,871 rows. Exactly 1,394 of them have profit at least twelve, with deficits from three through ten. This uses the degree-incidence identity $U=8+d+\sum_{v\in X}(r_v-8)-D/3$ and necessary edge and block counts on both sides. The call to an old high-degree sampling filter in the tuple generator is vacuous because the two tested sides each have exactly eight pairs. The general extremal bound of 26 on sixteen vertices in `allowed_u` is weaker than the independently published bound of 23 on an eight-pair side.

For a leaf with $k$ incident deletions and degree $r$, there are $7+k$ blue neighbors inside $X$. Blue neighbors without an internal blue block through that leaf require distinct exterior blue mates. Comparing with $2(16-r)-(7+k)$ exterior blue neighbors gives a minimum of $r-9+k$ internal blue blocks incident to the leaf. This justifies the terminal local bound. Its endpoint graph test is applied only when $k=0$. The exact local packing formula enforces the actual deficit, the chosen internal block count and the five leaf-degree totals for one common row. The added geometry uses the triangle common-neighborhood caps and forests, the seven-point bound, the six-clique bound and the two independently audited universal-degree restrictions.

The tight packing implications are counted directly. Let $Z,S,M$ count the selected blue blocks with zero, one and at least two deleted edges. Define $W=d-(S+M)$. A multi-edge block contributes its cost minus one to $W$, and each deleted edge unused by a selected block contributes one, so $W\ge M$. The profit is $Z-W$. With a zero-cost maximum $Q$ and threshold $p$, the relation gives $Z\ge p+W$ and $W\le Q-p$. If the tuple table requires $U\ge U_{\min}$, then $S=U-Z-M\ge U_{\min}-2Q+p$. All tight packing cardinality rows follow from these inequalities.

Twelve signs have direct RUP contradictions. Six use additional regenerated geometric clauses. Five use deletion orbit covers and corresponding pointed host formulas. An orbit blocking clause forbids exactly its labeled deletion word. If a host were assigned to such an orbit, permuting the distinguished pairs and switching their labels sends it to the listed marked graph. In the host stage, forced triangles are those whose removal makes $U\ge12+d$ impossible even in the local packing relaxation. The Hall inequalities merely narrow leaf degrees by counting how many leaves must draw from a given subset of the five classes. The least-constrained exterior degree range remains six through ten. After choosing a retained leaf and splitting over its degree options, its known spoke mates and exterior red blocks can be relabeled consecutively. The selected marks on ordinary edges have pairwise incompatible common mates, so they also admit the prescribed renumbering. The 74 archived host indices equal the regenerated set of pointed degree cases. The host formulas omit population-dependent SAT cuts and additional local profit caps.

| Sign | Orbit representatives | Covered labeled deletion words | Host scopes |
| ---: | ---: | ---: | ---: |
| 2389 | 4 | 32 | 4 |
| 2906 | 2 | 64 | 2 |
| 6825 | 12 | 41 | 12 |
| 6876 | 5 | 24 | 5 |
| 42218 | 51 | 360 | 51 |

Use `python evidence/degree-population/atlas33_prereq/check_eight_profit_chain.py` for an independent finite coverage and scope comparison. For local proof checking use `balanced-profit33.py 12 PATH --replay-present` on each of the three rebuilt files, `profit-shape33.py`'s `witnesses` replayer on each separate geometry file, and `profit-deletion-orbits33.py 12 MASK PATH --geometric --replay` on each orbit file. Pointed cases use `profit-pattern-host33.py ORBITFILE HOSTFILE --replay`. All terminal proof archives passed fresh replay with 125,003 total RUP additions. The counts are 3,937 from the direct proofs, 27,957 from the separately cut geometry proofs, 51,245 from the five orbit covers and 41,864 from the 74 pointed host cases. One pointed case closed by deterministic propagation.

To replay the separated geometry cases, run this Python snippet from the workspace root in the same scientific Python environment as the replayers.

```python
import json
from pathlib import Path
from runpy import run_path

source = Path("sail")
audit = Path("evidence/degree-population")
replay = run_path(str(source / "profit-shape33.py"))
types = json.loads((source / "balanced-profit-types33.json").read_text())
caps = json.loads((source / "neighborhood-zero-blocks.json").read_text())["8"]
atlas = replay["proj"]["graph_lookup"]()
for sign in (470, 2908, 2922, 6549, 6812, 42233):
    book = audit / f"balanced-profit12-separated-{sign}.json.gz"
    replay["witnesses"](12, sign, atlas, types, caps, book, 0, 0, True)
```
