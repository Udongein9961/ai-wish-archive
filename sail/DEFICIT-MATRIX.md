# A nonnegative incidence matrix bounds the common-neighbor count of every pair

In a balanced, sail-free STS(33), any two points have between **four and eight common neighbors in the color of their pair**. The lower bound follows by taking the ordinary inner product of two nonnegative integer vectors; it needs no enumeration. The construction also gives pointwise constraints for every order and every degree distribution.

Write \(n\) for the order, \(t=(n-1)/2\) for the blocks through a point, and \(b=nt/3\) for the number of blocks. Let \(B\) be the \(n\)-by-\(b\) incidence matrix, \(D\) the diagonal matrix of block colors \(+1,-1\), and \(S\) the symmetric pair-color matrix with diagonal zero and off-diagonal entries \(+1,-1\). Set \(\delta_i=2r_i-t\) for red block degree \(r_i\), \(\Delta=\operatorname{diag}(\delta)\), and \(v=S\delta\). Write \(J\) for an all-ones matrix of the indicated dimensions. Pair coverage gives

\[
BB^\top=(t-1)I+J,\qquad BDB^\top=S+\Delta,\qquad S\mathbf1=2\delta.
\]

Define \(L=(J+B-SBD)/2\). For \(i\) on block \(T\), its entry is zero. Otherwise if \(j\) pairs from \(i\) to \(T\) have the color of \(T\), then \(L_{iT}=2-j\). A sail-free coloring has \(j\le2\), so every entry of \(L\) is a nonnegative integer. Multiplying out and using the three identities above gives

\[
4LL^\top=(t-1)I+(b+2t+1)J+(t-3)S^2
 +4\delta\delta^\top-\Delta S-S\Delta-\mathbf1 v^\top-v\mathbf1^\top.
\]

For distinct \(i,j\) let \(c=S_{ij}\) and \(w\) be their common-neighbor count in color \(c\). Their degrees in that color, counting points, are \(t+c\delta_i,\ t+c\delta_j\). Among the other \(n-2\) vertices the number joined to both in the opposite color is \(w+1-c(\delta_i+\delta_j)\). Consequently the off-diagonal entries of the displayed Gram matrix satisfy

\[
4\langle L_i,L_j\rangle=b+2t+1+(t-3)(4w+4-n)
 +4\delta_i\delta_j-(2t-5)c(\delta_i+\delta_j)-v_i-v_j\ \ge0.
\]

In the balanced case at order 33, this reduces to \(\langle L_i,L_j\rangle=13w-42\). Thus \(w\ge4\). For the upper bound, let \(T\) be the block on the pair. Its third point is a common neighbor. Each of the seven other blocks of color \(c\) through \(i\) can supply at most one further common neighbor, since two on the same block would give a sail centered at \(j\). This proves \(w\le8\). [Independent rooted integer certificate](ORDER33-MOMENTS.md)

Keeping the red and blue columns separately gives a further balanced constraint. Write \(Q=(S^2-33I+J)/4\), so \(Q_{ij}=w-7\) off the diagonal. The red and blue incidence Grams equal \((15I+J+S)/2\) and \((15I+J-S)/2\). Direct expansion gives

\[
8L_{\rm red}L_{\rm red}^{\top}=209J+15I-29S+13S^2+S^3,\qquad
8L_{\rm blue}L_{\rm blue}^{\top}=209J+15I+29S+13S^2-S^3 .
\]

Both matrices are entrywise nonnegative. Since \(SQ=(S^3-33S)/4\), for every distinct pair we obtain \(\lvert S_{ij}+(SQ)_{ij}\rvert\le13w-42\). This limits common-neighbor fluctuations jointly at several points. [Spectral support bound](ORDER33-SPECTRAL.md)

There is also a block-pair form. With \(A\) the red pair adjacency matrix and \(\bar A=J-I-A\), one has \(Q=A^2+A-8I-8J\). The deficit columns on a red block \(T\) and a blue block \(U\) are \(2\mathbf1-A\mathbf1_T\) and \(2\mathbf1-\bar A\mathbf1_U\). Since \(A\bar A=8J-8I-Q\), their inner product equals \(12-8|T\cap U|-\sum_{i\in T,j\in U}Q_{ij}\). For intersecting opposite-color blocks this gives \(\sum Q_{ij}\le4\). In particular the eight off-diagonal pair labels \(8-w_{ij}=1-Q_{ij}\) across such blocks sum to at least four. No group action or root-type homogeneity is required.
