# Intersections of monochromatic six-cliques

Color each point-pair by its unique block in a red–blue Steiner triple system without a monochromatic sail. Write “red clique” for a clique in this pair coloring. For every red block, each point outside the block has a blue pair to at least one of its three vertices. The analogous rule holds for blue blocks. All arguments allow arbitrary hosts.

## A blue edge with a red clique in its common red neighborhood

Suppose the endpoints of a blue edge see every vertex of a red clique of size r in red, where r≥3. Each pair of the clique has a different completing point, outside the clique and the two endpoints. An internal red block would have one of the endpoints as a sail center. A block containing an endpoint and a clique pair would have another clique vertex as a sail center. Two pairs sharing an endpoint cannot share a completing point by pair uniqueness. If two disjoint clique pairs shared a completing point, an endpoint of one pair would center a sail on the block of the other pair. Both endpoints of the blue edge see all these completing points in blue, to avoid red sails.

Let w and h count common blue and common red neighbors of the blue edge, and let d₁,d₂ be its endpoints’ blue block degrees. Counting outside the two endpoints gives h=n−2d₁−2d₂+w. Each blue block at the first endpoint contributes at most one common blue neighbor, since otherwise the second endpoint centers a sail (its own block contributes one). Thus w≤min(d₁,d₂), h≤n−3w, and

$$n\ \ge\ r+3\binom r2.$$

At orders 31 and 33, r=5 is impossible. Seven-cliques were already excluded. Consequently a red five-clique extends to at most one red six-clique. [Seven-clique obstruction](CLIQUE-SEVEN.md)

Lean 4.8 verifies the forced blue adjacency to every completer and uniqueness of its defining unordered pair from the same-color triangle and no-sail rules. It also checks the common-neighbor count identity on arbitrary lists of blue adjacency pairs and its numerical consequence given the stated degree and clique-completer bounds. The SAT and LP portions below are external to the kernel. [Lean lemmas](CliqueSix.lean)

## Counting the compulsory completing points

Suppose two red six-cliques meet in exactly r vertices C, and let A,B be their disjoint sets of k=6−r private vertices. Assume 1≤r≤4. The completing points of pairs inside C are distinct and each has precisely its defining pair as red neighbors in C. Every point in A∪B sees each of these completing points in blue. The 2rk pairs joining C to A∪B have distinct completing points, each red to precisely its defining C endpoint in C. Indeed, any other vertex of C would otherwise center a sail. With the same C endpoint, distinct completing points follow from pair uniqueness. A cross-pair's completing point cannot belong to C∪A∪B. In its own six-clique any fourth point would center a sail. A candidate in the opposite private set is ruled out by another C point when r≥2. When r=1, a cross-pair's completing point **could a priori belong to the opposite private set**; this case requires a separate check below.

Every pair in A also has a distinct completing point with empty red signature on C, and likewise for B. These points lie outside C∪A∪B, as any point of C would center a sail if the completer were in the opposite private set. For r≥2 these counts give

$$n\ \ge\ 12-r+\binom r2+2r(6-r)+\binom{6-r}2.$$

For r=2,3,4 the right side is 33,33,31. Thus intersections of size two or three are impossible at order 31. At order 33, equality for r=2 or 3 forces the same set W of completing points for both private cliques, with a bijection between their edges. A vertex w∈W sees precisely the two endpoints of its corresponding pair in red in each clique. Every A–B edge is blue. Indeed, a red A–B pair would need a completer of empty C signature. Its red pairs to the appropriate w∈W have already been used in the two private blocks.

## Intersections of size four

For a fixed red four-clique C let T be all points red to every vertex of C. The six C-pair completers and the 4|T| distinct C–T completers above imply n≥10+5|T|, so |T|≤4. The pair graph on T has red maximum degree one by unique extension of red five-cliques. Two six-cliques meeting in C therefore give exactly four vertices T and two red matching edges. With C, T, the six pair completers, and 16 cross-pair completers, 30 points are specified.

Each red matching edge needs a completing point in the residual set W, of empty red signature on C. The already specified points give each vertex of C exactly 14 red neighbors. At order 31 the only residual point completes both red edges. At order 33 there are three residual points. If the red edges have different completing points, those two have empty signature and parity forces the third signature empty as well. With a common completing point, the remaining two residual signatures agree by parity. Any shared red neighbor in C must match these two residual points together, since all its other red pairs have already been used. Thus the common signature is empty or a singleton. These cases are exhaustive up to relabeling C and W.

The script fixes the indicated blocks and all determined colors, and runs the general STS and no-sail CNF on all labeled points with the identity group. It imposes the established bound of ten on both block degrees, and the codegree bound at the points of C whose neighborhoods are determined. CaDiCaL and Glucose independently returned UNSAT throughout.

|Order and branch|CaDiCaL conflicts|Glucose conflicts|
|---|---:|---:|
|31, common completer|2435|1055|
|33, distinct completers|31573|13905|
|33, common completer and empty signature|27852|14733|
|33, common completer and singleton signature|13027|11074|

Run `python sail/clique-six-overlap.py 31 --budget 220000` and repeat at 33. Add `--solver glucose4` to use Glucose. [Identity-group extension search](clique-six-overlap.py) · [Degree bounds](NEIGHBOR-TYPES.md)

In fact every four-clique at either order has at most **three** common neighbors in its color. For |T|=4 with exactly one red T-edge, its completer must again have empty signature. The remaining cases are the common-completer empty/singleton branches already described, with just this one edge prescribed red and the other five T-edges blue. At order 31 CaDiCaL/Glucose required 135/50 conflicts. At order 33 their counts were 6409/2021 and 702/416. Use `--red-pairs 1` for these runs. If T has no red edge, it is a blue four-clique. The six C-pair completers are blue to all of T, contradicting the already proved bound of four common neighbors applied in blue.
