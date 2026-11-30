# Candidate degree distributions at order 33

A two-colored Steiner triple system assigns each pair the color of its unique block. A monochromatic sail is equivalent to a block and an outside point joined to all three vertices of the block in its color. Write $r_v$ for the number of red blocks at $v$. The candidate distribution specifies the number of points with each value of $r_v$. Exchanging colors sends $r_v$ to $16-r_v$.

Fix a point and one color, called red. If its red block degree is $k$, the $2k$ red neighbors are paired by the blocks through the point. Between two pairs the red edges form a partial matching, since a vertex cannot see both endpoints of another pair in red. Complete each partial matching to a perfect one. If $d$ edges of these matchings are missing, the red graph on the neighbors has $k^2-d$ edges. In particular $d$ is independent of the choice of completion. Let $U$ be the number of blue blocks wholly among the neighbors. The local incidence constraints use $U$ and $U-d$.

## Bounds used by the population screen

1. The degree bounds give $6\le r_v\le10$. For a point of either block color, the published bounds on $U$ are 16 when $k=7$ and 23 when $k=8$. Both published bounds apply to arbitrary selections of the corresponding number of pairs. [Seven-pair certificate](https://github.com/Udongein9961/steiner-sail-bounds/blob/009fb3c12909a0c24159a1a1d6a648ee42efce94/evidence/paired-neighborhood/SEVEN-PAIR-ORDERS-31-33.md) · [Eight-pair certificate](https://github.com/Udongein9961/steiner-sail-bounds/blob/5ddd1b391ef028fdf79ced434132cddc3d0cdfbf/evidence/paired-neighborhood/README.md)
2. Every pair has at most eight common neighbors in its own color. The endpoint catalog at codegree ten, followed by the unrestricted codegree-nine catalog, covers both colors and allows six-cliques. The certificate tally and graph prerequisites are in [the replay instructions](ORDER33-REPLAY.md). The population screen with this cap and the block-count bounds leaves 140 distributions. [Geometric prerequisites](atlas33_prereq/PREREQUISITES.md)
3. For $k=8$, the successive deficit checks use the lists of 140, 139 and 138 distributions. The resulting $d\ge3$ permits a fresh population screen leaving 137. Rebuilding the saturated-spoke graph catalog and checking 23 signed matching cases gives $U-d\le11$. This chain starts with the 140 profiles from step 2. [Eight-pair proof chain](atlas33_prereq/EIGHT-PROFIT-CHAIN.md)
4. For $k=7$, a profit of at least ten admits one of 111 local graphs. Exactly seven of those graphs have enough packing capacity for profit at least eleven. The wider degree-row enumeration from 140 profiles and its packing-family and marked-leaf certificates rule out those seven. Applying the resulting $U-d\le10$ together with step 3 leaves 39 populations. Under those 39, the equality-ten case closes across all 111 graphs. The replay cover consists of 107 packing-family cases and 123 fixed-packing orbits on the other four graphs. This gives $U-d\le9$ for $k=7$. [Exact host scopes](ORDER33-REPLAY.md) · [Combined replay coverage](33-seven-profit10-full-replay-cover.json)

## Population arithmetic and terminal cases

The population ledger starts with every vector of counts in the admitted degree range satisfying the initial moment and divisibility tests, with one orientation under color exchange. Each realized coloring gives a nonnegative vector of block, witness, pair and neighborhood frequencies. The equality and inequality rows are obtained by counting these configurations in the same coloring. The verifier reconstructs each matrix, establishes the stated mass bound, and checks strict integer separation for every discarded nonempty matrix. Thus each actual degree distribution belongs to the retained set.

```text
python evidence/degree-population/replay_population33_without_deficits.py 0 8 --profit-cover
```

The exact screen from steps 1 through 4 checks 1,120 initial distributions. It finds 339 empty relaxations, checks 753 integer separators, and retains 28 distributions. It verifies the complete retained set against the frozen list.

The distribution with all 33 degrees equal to eight is excluded separately. In the absence of a fourteen-edge six-set, the local balanced count forces both color deficits to be eight and exactly six five-cliques through each point in the chosen color. The resulting 198 point–clique incidences cannot be a multiple of five. In the presence of a fourteen-edge six-set, 155 regenerated signature cases have host refutations. The geometric branch allowing fifteen edges is covered by the independent six-clique exclusion. [Balanced cases and replay](ORDER33-REPLAY.md)

The other terminal distribution has 18 points of degree eight and 15 of degree nine, or 15 of degree seven after color exchange. Work with the latter orientation. The two profit bounds and codegree cap imply a balanced root with at least three saturated blue neighbors of red degree seven and with one such neighbor having at most six red neighbors of degree seven. The selected root has a blue side consisting of eight leaves of each degree and blue-side profit eleven. Finite normalization then leaves 24 paired signings. The outer RUP proofs range over all possible deletion patterns and all assignments of the leaf degree classes. An exclusion for a particular deletion orbit uses a necessary exterior-incidence separator, a checked crossing-pair refutation, or an exhaustive cover by fixed internal block packings with exact separators. [Selector and local model](ORDER33-FINAL-PROFILE.md)

```text
python evidence/degree-population/replay_target33_tight_b_cover.py --slice 0 2
python evidence/degree-population/replay_target33_tight_b_cover.py --slice 1 2
```

Each command checks 12 of 12 signings. Together they verify 417,506 outer RUP additions and 299 deletion-orbit exclusions. The latter consist of 276 row-separation certificates, 22 refutations with 379,935 total inner RUP additions, and one exact cover of 96 fixed packings with integer separators.

The remaining 26 distributions are candidate counts up to color exchange. Each possible coloring without a sail would have one of these distributions. Existence of a coloring remains open at order 33.
