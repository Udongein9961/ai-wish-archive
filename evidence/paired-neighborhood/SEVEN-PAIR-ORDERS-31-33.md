# Seven selected red blocks at orders 31 and 33

In a sail-free red–blue block coloring of a Steiner triple system on 31 or 33 points, select any seven red blocks through a point \(p\). Their fourteen other points support at most **16 blue blocks**. The same result holds with both colors exchanged. This AI-assisted proof uses a written reduction and exact finite certificates.

## The point degree range

Put \(n=31\) or \(33\), \(h=n-1\), \(t=h/2\), and \(y_v=2r_v-t\) for red block degree \(r_v\). The signed pair color \(s_{uv}\) is \(1\) for red and \(-1\) for blue, with \(s_{vv}=0\). Its row sum at \(v\) is \(2y_v\). Put \(Q=\sum_v y_v\), \(A=\sum_v |y_v|\), \(B=\sum_v y_v^2\), \(C=\sum_v |y_v|^3\), \(Y_p=\sum_v s_{pv}y_v\) and \(T=\sum_p |y_p|Y_p\).

For a block not through \(p\), count its vertices joined to \(p\) in the block color. Let \(U_p\) count the blocks yielding one. The count can only be zero, one or two. If \(M_p\) counts blocks with both colors on their spokes and \(J_p\) sums the counts, then \(U_p=2M_p-J_p\). Pairs formed by one neighbor of each color count each mixed block twice, so \(2M_p=(h^2-4y_p^2)/4\). The number of blocks of color \(s_{pv}\) through \(v\), other than the block on \(p,v\), is \((h+2s_{pv}y_v)/4-1\). Summing it gives \(J_p=h(h-4)/4+Y_p/2\). Thus \(U_p=h-y_p^2-Y_p/2\) and \(\sum_p U_p=nh-2B\), since \(\sum_p Y_p=2B\).

Let \(N\) count disjoint red–blue block pairs. The block counts are \((nt\pm Q)/6\), and the number of intersecting red–blue block pairs is \(\sum_v (t^2-y_v^2)/4\). Therefore \(36N=n(n-9)h^2/4+9B-Q^2\). On a disjoint red–blue pair, the three red spoke counts from the blue block and the three blue spoke counts from the red block sum to nine. At least one is odd, so at least one is a one-spoke witness. A one-spoke witness centered at \(p\) can serve at most \((t+|y_p|)/2-2\) pairs. Its opposite-color block goes through \(p\), and two distinct such blocks meet the witnessed block. Hence the necessary inequality is

\[
0\le 18(t-4)nh-\frac{n(n-9)h^2}{4}+18hA-(36(t-4)+9)B-18C-9T+Q^2 .
\]

For any \(w\), subtracting \(w\) from the coefficients \(|y_p|\) in \(T\) and bounding each off-diagonal term gives \(T\ge 2wB-\sum_p (A-|y_p|)\lvert |y_p|-w\rvert\). The [degree-range checker](check_degree_range.py) enumerates magnitudes with \(B\le nh/2\), uses \(Q^2\le A^2\) to prune, then enumerates sign counts up to global color exchange. It also uses the following stronger bound on \(T\) for a fixed signed histogram.

At \(p\) of red degree \(a\) and blue degree \(g=t-a\), set \(F=\sum_{v\text{ red to }p}y_v\). Choosing the \(2a\) smallest or largest other deviations bounds \(F\). The condition \(U_p\ge 0\) gives another upper bound. To get further upper bounds let \(H\) be the number of red blocks wholly in the blue neighborhood and \(b\) the number with exactly two points there. No red block avoids \(p\) and has three red neighbors of \(p\). Subtracting the red block incidences in the red neighborhood from twice the red block count gives \(2H+b=(nt+Q)/3-at-F/2\). The \(g\) blue blocks at the center pair the blue neighbors, and a point in one pair can have at most one blue edge to another pair. Hence the red degree in the blue neighborhood is at least \(g-1\). If \(g\) is even, every vertex of degree exactly \(g-1\) contributes at least one incidence to a red block with only two vertices in the neighborhood, by parity. At each vertex, its internal red degree plus half the latter incidence count is at least \(g-1+1/2\) in that case. Summing, and using \(3(2H+b)=2(3H+b)+b\), gives

\[
2H+b\ge \left\lceil\frac{2g(g-1)+g\,\mathbf 1_{g\text{ even}}}{3}\right\rceil .
\]

The analogous bound for blue blocks gives a second inequality on \(F\). Since \(Y_p=2F-Q+y_p\), these bounds give lower and upper limits for each \(Y_p\). Starting at all lower limits, distribute the excess allowed by \(\sum_pY_p=2B\) in increasing order of \(|y_p|\). This minimizes the linear charge \(\sum_p |y_p|Y_p\) over the intervals and hence gives a valid lower bound for \(T\). The exact check excludes every profile with some \(|y_p|>5\) at order 31, and with some \(|y_p|>4\) at order 33. The resulting block degrees in either color lie in **5 through 10** and **6 through 10**, respectively.

## Projecting the extension

Suppose the selected neighborhood \(L\) of fourteen leaves supports seventeen blue blocks. The seven-pair catalog covers all possibilities. Explicit pair-preserving permutations group its 24 records into ten diagrams. These permutations preserve every red pair and the whole blue block list. All leaf pairs within the seven marked pairs are covered by their blocks through \(p\). The seventeen blue blocks cover another 51 pairs. Every remaining pair in \(L\) has its third point in the exterior \(D\), because a red block within \(L\) would have \(p\) as a same-color observer, and seventeen is the local maximum for blue blocks.

The points of \(D\) are divided by the color of their pair to \(p\). The red class has size \(e\in\{0,2,4,6\}\) by the point degree range. An exterior point has a type consisting of its class, its red neighbors in \(L\), and its red block degree. Its red neighbors in \(L\) must meet all seventeen blue blocks. When it belongs to the red exterior class, it may see at most one end of each marked red pair. At each joining-color pair with a leaf, count the known common neighbors in \(L\cup\{p\}\). This count is at most the exterior point's block degree in that color, since each of those blocks contributes at most one common neighbor. Each leaf's red degree to the exterior is \(2r_v-1-d_R(v,L)\), where \(d_R(v,L)\) counts its red neighbors within \(L\). We count one type per exterior point and one degree choice per leaf.

For an exterior point \(z\) and color \(c\), let \(s\) count its color-\(c\) neighbors in \(L\) and \(a\) count its color-\(c\) neighbors in \(D\), reserving its mate from the block on \(p,z\) when that block has color \(c\). The type fixes both counts. The blocks at \(z\) that complete a pair in \(L\) form a matching. Each such pair is uncovered, has both spokes of color \(c\), and has no same-color observer in \(L\). The center rules out red pairs in the matching of a red exterior point. If the matching has size \(m\), then \(s-2m\) further spokes at \(z\) complete blocks with exactly one point in \(L\). Hence \(0\le s-2m\le a\). If \(c\) is the color from \(z\) to \(p\), any other color-\(c\) block at \(z\) wholly in the exterior must meet the other exterior class. If that class has size \(b\), at most \(b\) such blocks occur, giving \(a-(s-2m)\le 2b\).

Consider red pairs in \(L\) with both ends red to an exterior point \(z\). The matching at \(z\) may cover some of these pairs. Every other uncovered pair of this kind has its completion among exterior blue neighbors of \(z\), because a red edge to the completing point would make \(z\) an observer. Two pairs cannot share a completion if they intersect, or if an endpoint of one is red to both ends of the other. The checker searches for an assignment to distinguishable blue neighbors of \(z\), choosing fresh labels in first-use order. A matching is discarded only if the search exhausts all possibilities. If it reaches its fixed node limit, the matching stays in the relaxation.

For a leaf pair \(x,y\) and color \(c\), consider the points of \(L\cup\{p\}\) joined to both \(x,y\) in the opposite color. Every opposite-colored pair among these points must be completed either by \(x\) or \(y\), or by a vertex that is a common color-\(c\) neighbor of \(x,y\). Otherwise at least one of \(x,y\) would see the full block in the block color. Conflicts between pairs sharing a third point are tested as above. A known candidate third point is allowed only if the resulting triple respects the fixed blocks through \(p\) and has no known same-color observer. For an exterior candidate the search supplies a fresh label and tests only the conflicts between pairs sharing it. This relaxation gives a lower bound on the number of exterior common neighbors in each color. For the pair's own color an upper bound is ten minus the already-known common neighbors. Each block at either endpoint contributes at most one such common neighbor, since two would make the other endpoint a same-color observer. The bound follows from the elementary degree range.

After subtracting the exterior spokes used in blocks meeting \(L\) twice, the remaining ones at each leaf \(x\) must be paired into blocks with two exterior points. For a spoke \(xz\) of color \(c\), record the class of \(z\) and the old points sharing color-\(c\) adjacency to both \(x,z\). The two old observer sets must be disjoint in a block through \(x\). The two exterior points also cannot both be red to \(p\) for a red block through \(x\). The number of such completed pairs is bounded by the available pairs between the indicated exterior classes. Within one class of size \(b\), reserve the \(b/2\) marked pairs. At most \(b^2/4\) pairs including the marked ones have the same color as the class, by the partial matching rule. Across the classes the product of the class sizes suffices as an upper bound. In the red class the pairs through \(p\) must also match disjoint red signatures in \(L\).

These inequalities and pair-coverage equalities count types, matchings, and pairings. A real extension supplies nonnegative integer values to every column, each at most \(\binom n2\). The certificates combine the rows with integer multipliers. A positive multiplier uses a row's upper bound and a negative multiplier its lower bound. For each negative weighted column coefficient, the verifier adds its absolute value times \(\binom n2\) to the weighted right-hand side. If there were an extension, this sum would be nonnegative. Every certificate makes it strictly negative, excluding all ten diagrams at both orders and all four values of \(e\).

## Reproduce

From this directory, install the pinned package specified in [requirements.txt](requirements.txt) and check the local catalog before running the degree and exterior verifiers. The exterior verifier reconstructs all rows and columns and uses exact Python integers. It needs no linear optimization solver.

```sh
python -m pip install -r requirements.txt
python seven_pair_catalog.py
python -I -S check_degree_range.py
python verify_selected_seven.py
```

The degree script reports maximal doubled deviations 5 and 4. The last command verifies ten separations per row of the table. The final column gives the largest adjusted weighted right-hand side in each group. The calculation can be split with `python verify_selected_seven.py --order 33 --extra-leaves 2`.

| Order | Additional red leaves | Largest adjusted right-hand side |
| ---: | ---: | ---: |
| 31 | 0 | −99,877,706 |
| 31 | 2 | −99,707,052 |
| 31 | 4 | −99,732,162 |
| 31 | 6 | −99,767,501 |
| 33 | 0 | −99,856,394 |
| 33 | 2 | −99,448,767 |
| 33 | 4 | −99,286,668 |
| 33 | 6 | −99,417,084 |

The raw degree distribution bounds of 44 and 26 require additional arguments. [Current status](../../STATUS.md#orders-31-and-33)
