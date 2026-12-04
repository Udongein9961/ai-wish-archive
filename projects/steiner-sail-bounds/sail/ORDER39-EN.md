# Every admissible order from 39 forces a monochromatic sail

Suppose that a red–blue block coloring of a Steiner triple system on $n$ points has no monochromatic sail. Write $h=n-1$. Let $s_{pv}=1$ for a red pair and $s_{pv}=-1$ for a blue pair, where each pair inherits the color of its block. Put $\delta_p=\sum_{v\ne p}s_{pv}$ and $D=\sum_p\delta_p^2$.

## Counting from each point

Fix $p$. For a block $T$ avoiding $p$, count the number $j$ of pairs from $p$ to $T$ with the color of $T$. The sail-free assumption gives $j\le2$. Let $U_p$ count the blocks with $j=1$ and $J_p$ be the sum of $j$ over all such $T$. Let $M_p$ count those $T$ whose three joining pairs to $p$ have both colors. Each such $T$ gives two pairs of vertices that see $p$ in different colors, and each such pair determines a unique $T$ avoiding $p$. Therefore $2M_p=(h^2-\delta_p^2)/4$.

For a vertex $v\ne p$, the number of blocks through $v$ of the color of $pv$ is $(h+s_{pv}\delta_v)/4$. Excluding the block on $pv$ gives

$$J_p=\frac{h(h-4)}4+\frac14\sum_{v\ne p}s_{pv}\delta_v.$$

For $j=0,1,2$, direct inspection gives $U_p=2M_p-J_p$. Summing the resulting expression uses $\sum_{p\ne v}s_{pv}=\delta_v$. Thus

$$U_p=h-\frac14\left(\delta_p^2+\sum_{v\ne p}s_{pv}\delta_v\right),\qquad U=\sum_pU_p=nh-\frac D2.$$

Multiplying the pointwise equality by $|\delta_p|$ and summing gives

$$\sum_p U_p|\delta_p|\le h\sum_p|\delta_p|+\frac{hD}{4}-\frac14\sum_p|\delta_p|^3.$$

The absolute value of the cross term before division by four is at most $(\sum_p|\delta_p|)^2-D\le hD$ by Cauchy–Schwarz.

## Disjoint pairs of opposite colors

Let $R,B$ count red and blue blocks, and let $I$ count intersecting opposite-color block pairs. Counting these intersections at their unique common point gives $16I=nh^2-D$. Since $6(R+B)=nh$ and $6(R-B)=\sum_p\delta_p$, Cauchy–Schwarz gives

$$4(RB-I)\ge\frac{(n-9)(nh^2-D)}{36}.$$

For a disjoint red and blue block pair, arrange its nine cross pairs in a $3\times3$ array, with the vertices of the blue block as rows and those of the red block as columns. If every row had an even number of reds and every column an even number of blues, the nine entries would be even in total. Thus some row or column gives a center $p$ and an opposing transversal $T$ with $j$ odd, hence $j=1$.

For a fixed such $(p,T)$, the opposite-colored partner must pass through $p$ and avoid $T$. At most $(h+|\delta_p|)/4$ blocks of the required color pass through $p$. Exactly two of them use a vertex of $T$: they are the unique blocks on its two opposite-colored joining pairs. They differ because $T$ already contains the pair of those two vertices of $T$. Consequently

$$4(RB-I)\le(h-8)U+\sum_p U_p|\delta_p|.$$

Put $m_i=n^{-1}\sum_p|\delta_p|^i$ and $t=\sqrt{m_2}$. Combining the bounds and multiplying by $36/(nh)$ yields the following necessary condition for a sail-free coloring.

$$ (n-9)(n-37)+\frac{8(n-18)}{n-1}t^2+\frac{9}{n-1}m_3\le36m_1.\tag{1} $$

## Eliminating the large orders

For $n\ge40$, use $m_1\le t$ and omit the nonnegative $m_3$ term. Completing the square gives

$$ (n-9)(n-37)\le \frac{81(n-1)}{2(n-18)}. $$

At $n=40$, the left side is 93 and the right side is $3159/44<72$. Thereafter the left side increases and the right side decreases.

For $n=39$, each red block through $p$ contributes two red neighbors, so $\delta_p=4\deg_R(p)-38\equiv2\pmod4$. For $z=|\delta_p|\in\{2,6,10,\ldots\}$ we have $(z-2)(z-6)\ge0$ and $z^3\ge2z^2$. Averaging gives $8m_1\le t^2+12$ and $m_3\ge2t^2$. Inequality (1) would therefore imply

$$60+\frac{186}{38}t^2\le54+\frac92t^2,$$

which is impossible. This proves the assertion at all admissible orders $n\ge39$. The [order-37 argument](ORDER37.md) treats the next smaller admissible order.

The parity observation is from the upstream proof. Lean checks the arithmetic consequences of the incidence bounds and the contradictions for order 39 and orders at least 40. The incidence argument is given above. [Upstream proof](https://github.com/1337isnot1337/solved-conjectures/pull/818) · [Lean source](Order39.lean) · [Verification receipt](../VERIFICATION.md) · [Chinese proof](ORDER39.md)
