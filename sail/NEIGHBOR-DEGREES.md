# Degree restrictions from the matching through a center

In a sail-free coloring, each point of an STS(33) belongs to **six through ten** blocks of each color. At order 31 the corresponding range is **five through ten**. Both conclusions apply to arbitrary hosts. The following argument strengthens the preceding order-33 moment test, which allowed a point on five or eleven blocks of one color. [Earlier moment bounds](ORDER33-MOMENTS.md)

## Counting within one neighborhood

Fix a center p on a red blocks and g blue blocks. Its 2g blue neighbors are paired by the g blue blocks through p. Between two pairs the blue edges form a matching: an endpoint seeing both vertices of another pair in blue would center a sail on that pair's block through p. The red degree of each of the 2g vertices within this neighborhood is therefore at least g−1. Write e for its number of red edges, H for the red blocks wholly inside it, and u for the red blocks with exactly two vertices inside it. No red block has three red neighbors of p. Then

$$e=3H+u,\qquad S=2H+u,\qquad 3S=2e+u.$$

In particular 3S ≥ 2g(g−1). For even g there is a parity improvement. If a vertex has internal red degree g−1, it is incident to at least one edge counted in u, since its wholly internal red blocks contribute an even degree. A vertex of larger red degree already contributes at least one unit of excess above g−1. Summing shows 2e−2g(g−1)+2u ≥ 2g and e+u ≥ g². Also 2e+u ≥ 2g(g−1)+g: at a vertex its internal degree plus half its number of incident uncovered edges is at least g−1+1/2. Thus

$$ S\ge m(g)=\left\lceil[2g(g-1)+g\,\mathbf1_{g\text{ even}}]/3\right\rceil.$$

For any center, S can also be computed by subtracting the red incidences in its red neighborhood, excluding blocks through p, from twice the total number of red blocks avoiding p. An avoiding red block has zero, one or two red neighbors of p, so its respective contribution is two, one or zero.

## Excluding degree eleven at 33 points

Suppose p has eleven red blocks. Write x_v=r_v−8, X for their sum and F for the sum of x over the 22 red neighbors of p. There are 88+X/3 red blocks. The preceding incidence count gives S=2X/3−F. The ten blue neighbors give e≥20, so 3S≥40.

There is only one point with absolute deviation three by the earlier moment bound. Suppose i of the remaining points have absolute deviation one and j have absolute deviation two. Substitution in the two earlier moment bounds gives i+3j ≤ 22. The integer check includes all i from 0 to 33 and j from 0 to 8; the previous squared-deviation bound of 34 suffices for this domain. But

$$3S=6+2\sum_{v\text{ blue from }p}x_v-\sum_{v\text{ red from }p}x_v
\le6+(i+2j)+(10+j)\le38.$$

Indeed the sum of absolute deviations over any ten of the other points is at most 10+j. This contradicts the lower bound of 40. Swapping colors excludes red degree five. Lean verifies both the finite inequality on i and j and the concluding contradiction. Lean module

## Degree profiles at order 33

For arbitrary x=x_p put a=8+x, g=8−x and again F equal to the sum of deviations of the red neighbors of p. The two colors give

$$ S_R=48-16x+2X/3-F,\qquad S_B=48+15x+X/3-F.$$

The preceding bounds give a cap on F for each center. The signed sum of neighboring deviations is Y_p=2F−X+x. Its possible range also follows by taking the least or greatest 2a entries of the other points, and from 32−4x²−Y_p≥0. The identity that the Y_p sum to four times the squared-deviation sum forces a given total within these ranges. Assigning their excess over the lower bounds in order of increasing |x| minimizes the charge sum of |x|Y_p. Of 1,120 signed profiles, up to exchanging colors and imposing the divisibility of the red block count, this integer test leaves 461, representing 99 absolute profiles. Integer range calculation

An additional relaxation counts red and blue blocks by the unordered triple of their point degrees. It enforces exact coverage of each pair of degree classes, red degrees, and the bounds on F above. For each proper union of degree classes it bounds the edges of either color by the six-partite Turán number, using the exclusion of monochromatic seven-cliques. It bounds internal blocks of either color on t points by t²/9. To see the latter, for each internal block its three internal block degrees sum to at most t, since each outside point sees at most two vertices of the block in its color. Summing and using Cauchy–Schwarz gives the bound. [Seven-clique proof](CLIQUE-SEVEN.md)

Two extra counts per degree class record the numbers u for the two colors. Their sum is the known one-spoke witness count. The relations e=3H+u, S=2H+u, e≥g(g−1), H≤(2g)²/9 and (for even g) e+u≥g² impose the corresponding linear constraints. Finally the opposite blocks supported by all one-spoke witnesses must cover every disjoint opposite-color pair.

This test leaves 375 signed profiles or **93 absolute profiles** of the earlier 185. Every numerical infeasibility used for this exclusion is followed by a separating row combination checked with integer arithmetic. For a realization, the total mass of block and witness variables is 1232−8∑x². This mass bounds the effect of rounding the row multipliers. A surviving fractional profile does not establish the existence of a coloring. [Verifier](degree33-blocks.py)
