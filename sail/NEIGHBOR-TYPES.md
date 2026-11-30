# Local neighborhood compositions and block codegrees

Among the signed candidate degree profiles of sail-free two-colored Steiner triple systems, the relaxation below leaves **454 profiles at order 31** and **285 profiles at order 33**, with global exchange of red and blue identified. Forgetting the signs of the degree deviations leaves respectively **29** and **82** profiles. The preceding block-degree relaxation gave 785/36 and 375/93. The new bounds apply to arbitrary hosts. The feasible profiles are necessary candidates.

Write $t=(n-1)/2$. The color degrees of each point count incident blocks, so red degree $a$ means $2a$ red neighbors. Let $N_i$ be the multiplicity of red block degree $i$. Use the unordered, colored block counts by triple of degrees in the [earlier model](NEIGHBOR-DEGREES.md).

### Enumerating the type of one center

At a center $p$ of degree $a$, enumerate all vectors $R_i$ of numbers of red neighbors of degree $i$, with sum $2a$ and $0\le R_i\le N_i-[i=a]$. Then $B_i=N_i-[i=a]-R_i$ are the blue neighbor counts. Put $g=t-a$, $F_R=\sum iR_i$ and $F_B=\sum(t-i)B_i$. If $M_R,M_B$ are the total numbers of blocks of the colors, put $S_c=2M_c-F_c$. In the *opposite*-color neighborhood of $p$ let $H_c$ count internal $c$-blocks, $u_c$ count $c$-blocks with exactly two vertices there, and $e_c$ count internal $c$-pairs. As in the preceding model,

$$S_c=2H_c+u_c,\quad 2e_c=3S_c-u_c,\quad u_R+u_B=n-1+4ag-F_R-F_B.$$

For red blocks the following bounds hold (swap colors for the blue version).

* The matching at $p$ gives $e_R\ge g(g-1)$ and, for even $g$, $e_R+u_R\ge g^2$. Each of the $2g$ blue neighbors of degree $i$ has at most $\min(2g-2,2i)$ red incident pairs inside the blue neighborhood, since its mate is blue. This bounds $2e_R$ by the sum of these minima.
* $u_R,H_R$ are nonnegative integers, and $H_R+u_R\le M_R-a$ since they count distinct red blocks outside $p$. Bound $H_R$ by the linear Turán number of the sail on $2g$ vertices. For sizes $3k,3k+1,3k+2$ in the range used, its values are $k^2,k^2+1,k^2+k$. At sizes 12 and 18 lower the first bound by one using the [neighborhood transversal obstruction](TRANSVERSAL-OBSTRUCTION.md). [Extremal theorem](https://arxiv.org/html/2005.07918)

These give closed intervals for $u_R,u_B$ and their parities $u_c\equiv S_c\pmod2$. Intersect the intervals using their prescribed sum. Keep both endpoints when nonempty. At fixed $R_i$, all subsequent column coefficients are affine in $u_R$, so discarding interior values preserves the convex hull. In particular this remains valid when the two endpoints belong to different actual designs, or neither is realized.

Count centers of each type by nonnegative variables. Their mass in class $a$ is $N_a$. Their total $R_i$ equals the number of oriented $a$-to-$i$ red adjacencies counted in the actual red blocks, each block $T$ contributing $m_a(T)(m_i(T)-[i=a])$. The two $u$ totals for class $a$ agree with the previous one-spoke variables.

### Pair and triangle constraints

For a $c$-pair $xy$, let $w(xy)$ be its number of common $c$-neighbors. Then

$$1\le w(xy)\le\min(d_c(x),d_c(y)).$$

The mate in the block of $xy$ is a common neighbor. Each other $c$-block through $x$ can contribute at most one of its other two points; otherwise $y$ centers a sail on this block. Interchange $x,y$ for the second bound.

For every colored block type and each unordered endpoint degree type in it, introduce a variable summing $w$ over those pairs in those blocks. The preceding two bounds apply termwise. For an actual $c$-block $T$ let $D=\sum_{x\in T}d_c(x)$. Over the $n-3$ points outside $T$, the numbers of spokes matching $c$ are 0, 1 or 2 and sum to $2D-6$. Writing $m_2$ for the count with two matches gives $2D-n-3\le m_2\le D-3$. The three pair codegrees sum to $m_2+3$. Hence the model imposes

$$2D-n\le\sum_{xy\subset T}w(xy)\le D.$$

Two identities connect these block variables to the center types.

1. Sum the red common-neighbor count over all pairs of unordered endpoint classes $i,j$. A center contributes $R_iR_j$ for $i\ne j$, or $\binom{R_i}{2}$ when they coincide. Each red pair contributes $w$. Each blue pair contributes $w+2i+2j-(n-2)$: take complements of both red neighborhoods within the $n-2$ points other than the endpoints. Counts of blue pairs come directly from their unique blocks.
2. For $p$ of degree $a$, summing $w(pq)$ over red neighbors $q$ counts twice the number of red triangles of the pair graph through $p$. This number of triangles equals $\binom{2a}{2}-e_B$, since the pairs inside the red neighborhood partition by color. Similarly the blue triangle count is $\binom{2g}{2}-e_R$. Sum both identities over every center class.

### Reproduction and exclusions

The code enumerates 998 signed candidates for order 31 and 1,120 for order 33. For each excluded profile either some center class has no admissible local type or the code verifies an integer separating row combination. The additional mass in the relaxation is at most $n+t\binom n2$, counting centers and upper-bounding every pair codegree by $t$. The verifier bounds the roundoff effect on all columns using this mass and verifies strict separation by exact integer arithmetic. No infeasibility status from the LP solver alone suffices. Both runs completed without an undecided solver status. As a positive control, the explicit order-27 sail-free design's degree profile (18 points of degree 7 and nine of degree 6) passes the extended relaxation.

```sh
python sail/neighbor-types.py 31 --out sail/neighbor-types-31.json
python sail/neighbor-types.py 33 --out sail/neighbor-types-33.json
```

The JSON files list every surviving signed and absolute profile. Absolute vectors index the multiplicities of $|2i-t|$ starting at $t\bmod 2$ in steps of two. At order 31 there are 1, 12, 16 absolute profiles with maximum deviation 1, 3, 5 respectively, and $\sum_p(2a_p-t)^2\le127$. At order 33 the corresponding counts are 1, 30, 51 for maxima 0, 2, 4, and the squared-deviation sum is at most 132. Use `--control` on either command to check the point and block formulas directly on the 27-point witness. The interval enumeration and separating certificates are computer-assisted. The reduction and incidence identities above have written proofs.
