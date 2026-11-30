# Seven monochromatically joined points force a sail at orders 31 and 33

Color a point pair by the unique block containing the pair. In a sail-free two-colored Steiner triple system of order 31 or 33, neither pair color has a clique of size seven.

Suppose seven points K form a red clique. The third point of each pair of K lies outside K, since a red triple inside K admits any fourth clique vertex as a sail center. The 21 third points are all distinct. Two pairs sharing an endpoint cannot have the same third point by pair uniqueness. For disjoint pairs with the same third point, an endpoint of one would center a red sail on the block of the other. Denote these 21 points by P, and the remaining points by F. A point of P is red to exactly its defining two vertices of K, since any other red neighbor in K would center a sail on its defining block.

For u in K, every red edge from u to F must be completed by another point of F. All its red pairs to K or P already occur on the six specified blocks through u. Thus the red neighbors of u in F are matched in pairs, and the same F-pair cannot be used at two different u. In particular each w in F has at most |F|−1 red neighbors in K. For a blue block wholly outside K, the red neighborhoods in K of its three vertices must cover K. Otherwise an uncovered clique vertex centers a blue sail on that block.

## Order 31

Here F has three vertices, so every outside point sees at most two vertices of K in red. Three such neighborhoods cannot cover seven points. Hence every blue block meets K, and every blue edge inside the 24-point outside set O is completed on K. At any vertex of O its blue degree within O is at most seven, and at a vertex of P it is at most five. Indeed its blue pairs to other outside points need distinct blue partners on K.

A red block contained in O and meeting P would need blue edges to all 21 other vertices of O. Its three points provide at most 5+7+7=19 such edges. Hence no block contained in O can meet P. But then the 23 pairs from a fixed point of P to other outside points must all be completed by distinct vertices of K. This is impossible.

## Order 33

Now |F|=5. Write D for the number of red pairs between K and F. Call w in F heavy if it sees at least three vertices of K in red, and let h count the heavy points. Then 3h ≤ D and h ≤ 5. A blue block outside K cannot lie wholly in P. If it has two vertices in P, its third vertex must be heavy.

Each heavy point w occurs in at most three such blocks. Its number of red neighbors in K is three or four. If three, the four remaining clique vertices must be covered by two disjoint pairs indexing the two P-points. There are just three partitions of four points into two pairs. If four, the three remaining vertices must be covered by two pairs; at least one pair lies inside the remaining three-set. There are only three such pairs, and the corresponding P-point can be used only once with w.

Let I be the number of blue blocks entirely outside K. The blocks just counted contribute at most 3h. Every other such block uses a pair of F. Of the ten F-pairs, D/2 already occur on red blocks through K. Therefore

$$I\le 3h+10-D/2.$$

Put x_v equal to the red block degree at v minus eight, and X equal to the sum of x_v. There are 88−X/3 blue blocks in all. At u in K the red pair degree is twelve plus its number of red neighbors in F. All blue blocks through K meet it once, so there are 70−D/2 of them. Subtracting gives

$$I=18+D/2-X/3,\qquad X\ge 24+3D-9h.$$

In particular X ≥ 24. Also twice the sum of the deviations on K is D−28. Taking absolute values gives

$$33\ \ge\ \sum_v|x_v|\ \ge\ X-2\sum_{u\in K}x_u=X+28-D.$$

The first inequality is the previously verified order-33 moment bound. Thus D ≥ 19. But using h ≤ 5 in the lower bound for X and comparing with X ≤ D+5 yields 2D ≤ 26. This contradiction concludes the proof. [Absolute degree bound](ORDER33-MOMENTS.md)

Lean 4.8 checks the two small pair-cover counts and the final integer inconsistency for order 33. The incidence arguments above prove the hypotheses. [Lean module](CliqueSeven.lean)
