# Restrictions on a sail-free system at order 33

Assume that a Steiner triple system on 33 points has a sail-free red-blue block coloring. With \(x_p\) the red block degree at \(p\) minus eight, and \(A,B,C\) the sums of \(|x_p|,x_p^2,|x_p|^3\), the following are necessary.

* The red and blue degrees at every point belong to \([5,11]\).
* At most one point has \(|x_p|=3\). The full degree profile satisfies \(A\le33,\ B\le34\).
* Let \(E\) count disjoint opposite-color block pairs having three one-spoke witnesses, and \(k\) count nonzero \(x_p\). Then \(18E+48A\le6336\). In the balanced case \(E=352\) exactly.

Use \(S\) with zero diagonal and entries \(+1\) for red, \(-1\) for blue. Its row sums are \(4x_p\). Write \(X=\sum_p x_p\). A disjoint opposite-color block pair has six matching-spoke counts, all at most two and totaling nine, so it has one or three one-spoke witnesses. There are \(176\) blocks and the difference of the color class sizes is \(2X/3\); the number of opposite-color intersecting pairs is \(\sum_p(8+x_p)(8-x_p)\). Thus the number \(N\) of opposite-color disjoint pairs satisfies \(4N=22528+4B-4X^2/9\).

By [the center identity](ORDER39.md), \(U_p=32-4x_p^2-\sum_q s_{pq}x_q\) counts one-spoke witnesses centered at \(p\), with \(\sum U_p=1056-8B\). By the signed identity in [order37-local.md](order37-local.md), their red-minus-blue transversal count is \(W_p=-(S^3)_{pp}/4-29x_p\). A witness on a sign-\(\tau\) transversal at \(p\) has \(6-\tau x_p\) admissible opposite blocks through \(p\). Summing gives the exact identity
\[
    8E=2816-80B+\sum_p x_p(S^3)_{pp}+\frac{4X^2}{9}.
\]
Alternatively bound each factor \(6-\tau x_p\) by \(6+|x_p|\), put \(T=\sum_{p\ne q}|x_p|s_{pq}x_q\), and obtain
\[
      2E\le704+32A-49B-4C-T+X^2/9.
\]
The two centerings give \(T\ge -(A^2-B)\) and \(T\ge4B-(33+A-2k)A+B-A\). Using \(X^2\le A^2\) gives
\[
\begin{split}
18E&\le6336+288A-450B-36C+10A^2,\\
18E&\le6336+(594-18k)A-486B-36C+10A^2 .
\end{split}
\]
Here \(A^2\le kB,\ C\ge B\ge A\). For \(k\le15\), the first right-hand side is at most \(6336+(10k-198)A-120(B-A)-36(C-A)\), and \(10k-198\le-48\). For \(k\ge15\) the second gives the same result with \(72-8k\le-48\) as coefficient of \(A\). Thus
\[
   18E+48A+120(B-A)+36(C-A)\le6336 .
\]
A single point with \(|x|\ge5\) would contribute at least 6960 to its left-hand side. Enumerate the nonnegative multiplicities of \(0,1,2,3,4\) summing to 33. Among the resulting 66,045 profiles, exactly 185 survive the two preceding inequalities with \(E\ge0\); their moment bounds are as stated. The unrelaxed signed expression above still applies to those profiles. The presence of profiles on this list establishes no coloring. [Exact integer enumeration](order33-moments.cjs)
