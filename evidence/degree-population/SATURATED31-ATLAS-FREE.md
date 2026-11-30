# The saturated eight-block side at order 31

An eight-block red root whose red neighborhood spans 56 red pairs has at most thirteen blue blocks within that neighborhood, under the no-six-clique branch and the independently established population and local bounds used below.

Consider an order-31 sail-free coloring in the branch without monochromatic six-cliques. Use the independently established own-color pair-codegree bound seven, the triangle common-neighborhood bound five, and the positive deficit of every native seven-pair side. A monochromatic four-clique has at most two same-color common neighbors. Otherwise three common neighbors form a triangle of the opposite color. The six distinct mates of the four-clique pairs are all common neighbors of that triangle in its color, exceeding five. A seven-point set with at least nineteen same-color edges either contains a monochromatic six-clique, or its only two opposite edges are disjoint. In the latter case the nine same-color edges among the five common neighbors of one opposite edge require nine distinct mates incident in the opposite color to both its endpoints, contradicting seven.

Let the root have eight red and seven blue blocks, and let $X$ and $Y$ be its red and blue neighbors. The sixteen vertices of $X$ span at most 56 red edges since its sixteen red spokes have own-color codegree at most seven. At equality every spoke has codegree seven. Red cross-edges between any two marked root pairs form a matching. Completing the matchings on eight pairs gives the 243 switching classes, and exactly a perfect matching of completed edges must be deleted to realize the saturated side. Ordinary common-neighbor graphs at the saturated spokes are filtered by the geometric bounds above. A leaf of red degree nine also satisfies the weaker degree-eight test in this stage since its mate capacity is smaller. A genuine blue block within $X$ is an eligible blue triangle, seen entirely in blue by no other point of $X$. Its edges do not belong to another block. Thus an exact packing of 14 eligible triangles must exist if $X$ contains at least 14 blue blocks.

Replaying the four enumeration shards regenerates all 9,963 labeled saturating cases with a 14-triangle packing. The initial reconstruction used the older marked list as a routing table. Of the 6,898 outside that list, the pair-mate replayer excluded 6,822. The initial reconstruction also checked the old relabelings, 313 representative pair contradictions and 38 exclusions by exact packing capacity. The remaining representatives and the 76 additional marked cases give the 40 matrices. The standalone replayer regenerates each of the 9,963 labels and checks it directly. It either constructs and verifies an explicit marked isomorphism to one of the 40 representatives, or computes incompatible pair bounds. It reads the corrected 40-graph catalog and reconstructs each representative's degree rows from the independent population cover.

Let $S_X$ and $S_Y$ be the sums of red block degrees over $X$ and $Y$, and $T_R$ the global red block count. The red edges crossing $X$ and $Y$ number $2S_X-128$, since $X$ already has 56 red edges and its 16 root spokes. It follows that $Y$ spans $64-S_X+S_Y$ red edges and $27+S_X-S_Y$ blue edges. The actual blue deficit is $d_Y=22-S_X+S_Y$. The own-blue codegree of the spoke from the root to a leaf of red degree $r$ in $Y$ is at most $\min(7,15-r)$. These give

$$d_Y\ge1,\qquad 0\le2(49-d_Y)\le\sum_{y\in Y}\min(7,15-r_y).$$

There are 64 blue pairs within $X$. The seven blue root blocks are the only blue blocks disjoint from $X$. Counting the blue block incidences over $X$ therefore gives $U_X=S_X-T_R-28$. These identities and the 83 population cover give 1,563 preliminary rows. The older row extraction used $7-d_Y$ in place of $d_Y$ and imposed an own-color cap on the opposite-color edges. Its 2,126 rows are retained only for replaying the earlier separators. The corrected catalog has 517 rows absent from that subset and all 40 graphs still have support. The corrected matrix replay uses the new catalog, including when an earlier separator happens to transfer.

The related seven-side profit test needs the saturated cap only at $d_Y\le4$. The identity $U_X+U_Y=28$ follows because every block crossing $X,Y$ consumes exactly two of the $16\cdot14$ cross pairs, and 15 blocks pass through the root. If $U_Y-d_Y\ge10$ and $d_Y\ge5$, then $U_X\le18-d_Y\le13$ directly. The 517 additional rows all have $d_Y\ge5$. This observation explains why the broadened saturated-side audit has no effect on the seven-side profit test once the saturated-side certificates cover the $d_Y\le4$ subset.

The exterior variables count points in $Y$ by red degree and red signature on $X$. A selected interior block of $X$ forces every exterior vertex to have a red edge to that block. Uncovered same-color pairs of $X$ use disjoint matchings through each exterior vertex. Each pair supplies one block in the system, including the marked red pairs already on root blocks. A point of red degree $r$ and red signature of size $k$ has $w=13-2r+k$ blue neighbors within $Y$. One is its root block mate and the other $w-1$ give blocks with one point of $X$. Thus its blue matching through pairs in $X$ has size $15-r-w$. Any red pair among the red neighbors in $X$ of this exterior vertex either completes at this vertex, at the root if it is a marked pair, or at a blue neighbor of the exterior vertex in $Y$. The pair-mate compatibility rows enforce that restriction. Counting degree classes, pair codegrees, clique neighborhoods and uncovered pairs yields the integer incidence matrix.

A row multiplier uses the upper endpoint if positive and the lower endpoint if negative. For row weights $w$, the resulting inequality is $w^TAz\le B$. If all column coefficients $c_j=(w^TA)_j$ are nonnegative, a negative $B$ gives a contradiction. A bounded certificate may have negative coefficients. Each count is at most 465 because no variable counts more objects than total pairs of the system. Thus a bounded certificate uses $B+465\sum_{c_j<0}|c_j|<0$. Replay recomputes both quantities with integers.

Use the following commands from the research workspace with the project dependencies on the Python import path. The recorded replay environment used CPython 3.14.7, NumPy 2.5.2, SciPy 1.18.1 and python-sat 1.9.dev25.

```text
python evidence/degree-population/rebuild_clique_bounds.py triangle 31 --replay
python evidence/degree-population/replay_saturated31_cover.py 0 4
python evidence/degree-population/replay_saturated31_cover.py 1 4
python evidence/degree-population/replay_saturated31_cover.py 2 4
python evidence/degree-population/replay_saturated31_cover.py 3 4
python evidence/degree-population/replay_saturated31_elementary.py
```

The triangle replay reports two certificates with 166 additions. The graph-cover replay gives these totals.

| Shard | Signing classes | Packed labels | Pair contradictions | Checked marked isomorphisms |
| --- | ---: | ---: | ---: | ---: |
| 0 | 61 | 3,422 | 3,150 | 272 |
| 1 | 61 | 1,114 | 1,088 | 26 |
| 2 | 61 | 2,532 | 2,524 | 8 |
| 3 | 60 | 2,895 | 2,770 | 125 |
| Total | 243 | 9,963 | 9,532 | 431 |

The 431 labels hit all 40 representatives. Shard zero also compares the complete generated signed template table and regenerates each representative's degree support.

The last command reports `40 of 40 exact replays. Missing []`. The 33 single-matrix cases and 13 terminal packing-family nodes use 46 integer separators with 214,973 weights in total. Each terminal matrix has a strictly negative right-hand side after applying the count-variable bounds. Certificates of the older row subset are kept in their original archives.
