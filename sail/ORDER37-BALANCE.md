# Every sail-free coloring at order 37 must have nine blocks of each color at every point

Consider an arbitrary Steiner triple system on 37 points with a red-blue block coloring. If even one point has a red block degree different from nine, the coloring contains a monochromatic sail.

Assume there is no such sail. Write $S=(s_{pq})$ for the symmetric matrix with zero diagonal, $+1$ on red pairs and $-1$ on blue pairs. Put $x_p=r_p-9$, where $r_p$ is the red block degree. Each red block at $p$ contributes two neighbors, so $\sum_qs_{pq}=4x_p$. Write
$$
  A=\sum_p|x_p|,\quad B=\sum_p x_p^2,\quad C=\sum_p|x_p|^3,
  \quad X=\sum_p x_p,\quad k=\#\{p:x_p\ne0\}.
$$

For an outside point $p$ and a block $H$, let $j$ count spokes of the block color, and $U_p$ count the pairs with $j=1$ centered at $p$. The pointwise identity in [ORDER39.md](ORDER39.md) gives
$$
   U_p=36-4x_p^2-\sum_q s_{pq}x_q,\qquad \sum_p U_p=1332-8B.
$$
Let $N$ count the disjoint opposite-color block pairs. The total block count is 222 and the difference between red and blue block counts is $2X/3$. Their product is $12321-X^2/9$. There are $\sum_p(9+x_p)(9-x_p)=2997-B$ intersecting opposite pairs, each counted once. Hence
$$
              4N=37296+4B-\tfrac49 X^2 .
$$
Every disjoint opposite pair has at least one witness with $j=1$: the six matching counts sum to nine, and none exceeds two. A witness at $p$ on a block of sign $\tau$ can be used by exactly $9-\tau x_p-2$ opposite blocks through $p$; the two opposite spokes through points of the transversal are distinct and must be excluded. Consequently $4N\le28\sum_pU_p+4\sum_p |x_p|U_p$. Substituting both identities gives
$$
  0\le36A-57B-4C-T+X^2/9,\qquad
  T=\sum_{p\ne q}|x_p|s_{pq}x_q .
$$

We bound $T$ twice. First $T\ge-(A^2-B)$, by summing the absolute values of the off-diagonal terms. Second, subtract one from $|x_p|$, and use the column sums of $S$:
$$
 T=4B+\sum_{p\ne q} (|x_p|-1)s_{pq}x_q
   \ge4B-(37+A-2k)A+(B-A).
$$
Here $\sum_p ||x_p|-1|=37+A-2k$ and the removed diagonal absolute terms sum to $\sum_p |x_p|\,||x_p|-1|=B-A$. Both formulas use integrality. Substitution and $X^2\le A^2$ yield simultaneously
$$
0\le324A-522B-36C+10A^2,\qquad
0\le(666-18k)A-558B-36C+10A^2 .
$$

If $A>0$, integrality gives $C\ge B\ge A>0$, and Cauchy–Schwarz on the support gives $A^2\le kB$. For $k\le23$ the first right-hand side is at most $(324-522-36+230)B=-4B<0$. For $24\le k\le37$, the second is at most $(666-18k)A-(594-10k)B\le(72-8k)A<0$, since $594-10k>0$. Thus $A=0$. This argument makes no preliminary bound on individual degrees.

The numerical elimination from the two estimates on $T$, including both support cases, has been checked by Lean 4.8.0. The point/block counting and elementary moment bounds are justified above. [Lean source](Order37Balance.lean)

## A multiplicity bound for all colorings of order 37

Without the sail-free assumption, let $L_p$ count the monochromatic sails centered at $p$ and $L=\sum_p L_p$. Then
$$
  64\sum_p|r_p-9|\ \le\ 270L+36\sum_p|r_p-9|L_p
  \ \le\ (270+36\max_p|r_p-9|)L .
$$
In particular $L\ge(32/297)\sum_p|r_p-9|$.

Indeed, let $O_p$ count odd matching-spoke counts $j$ at $p$. For $j=0,1,2,3$ one has $[j\text{ odd}]=2[j\in\{1,2\}]-j+4[j=3]$. Thus $O_p=36-4x_p^2-\sum_q s_{pq}x_q+4L_p$. The six matching counts for a disjoint opposite-colored block pair still sum to nine, so there is an odd one. A $j=3$ witness has two more available opposite-color partner blocks than a $j=1$ witness with the same center and transversal color. Therefore $4N\le 28\sum O_p+4\sum |x_p|O_p+8L$. In both previous integer moment inequalities the new additive term on the right is $V=270L+36\sum |x_p|L_p$. For $k\le17$, the first right-hand side before adding $V$ is at most $(10k-234)A\le-64A$; for $k\ge17$, the second is at most $(72-8k)A\le-64A$. This proves $V\ge64A$. Since $|r_p-9|\le9$, the uniform coefficient follows. Lean theorem [quantitativeRelease](Order37Balance.lean) checks the elimination with an arbitrary additive slack.
