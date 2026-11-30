# Exact constraints on a sail-free coloring at order 37

Let \(S\) have zero diagonal and entries \(s_{pq}=+1\) for red, \(-1\) for blue on the unique block through \(p,q\). Set \(\delta=S\mathbf1,\ D=\sum_p\delta_p^2,\ Q=\sum_p\delta_p\). Assume there is no monochromatic sail. Write \(j(p,T)\) for the number of matching spokes from \(p\) to a transversal \(T\) avoiding \(p\). Let \(W_p\) be the number of red transversals with \(j=1\) less the corresponding number of blue transversals.

For any \(n\), \(W_p=-((S^3)_{pp}+(n-4)\delta_p)/4\). Indeed, writing \(\tau\) for the sign of \(T\), its contribution to \(W_p\) is
\[
  \tau [j=1]=-\tfrac12\left(\tau\sum_{\{x,y\}\subset T}s_{px}s_{py}
                        +\sum_{x\in T}s_{px}\right).
\]
This follows by substituting \(j=0,1,2\). The first inner sum across \(T\) equals \((S^3)_{pp}/2-\delta_p/2\), since each excluded pair on a block through \(p\) contributes its block sign. The second sum equals \((n-3)\delta_p/2\).

For a disjoint pair of opposite-color blocks, the six matching counts have sum nine and are in \(\{0,1,2\}\). The number of counts equal to one is exactly one or three. Write \(E\) for the number of pairs with three. Counting the witnesses in both directions at order 37 gives
\[
  8E=\tfrac14\sum_p\delta_p(S^3)_{pp}-6D+Q^2/36.
\]
Specifically a \(j=1\) transversal of sign \(\tau\) at \(p\) has \((36-\tau\delta_p)/4-2\) disjoint opposite-color partner blocks through \(p\). The total number of opposite-color disjoint pairs equals \((37^2\,36^2-Q^2)/144-(37\cdot36^2-D)/16\); the total number of \(j=1\) transversals over centers is \(37\cdot36-D/2\). Subtract the pair count from the witness count and use the formula for \(W_p\). In particular a balanced coloring (\(\delta=0\)) has \(E=0\).
