# A shorter degree-ten universal-vertex exclusion

Consider a hypothetical sail-free block bicoloring of an order-33 Steiner triple system with six points joined by fourteen red pairs. A universal point in this six-set sees the other five in red. There are four universal points. The known block degree range is 6 through 10 and the global own-color pair codegree bound is eight. The proof needs only the finite exclusions for universal pairs with endpoint degrees and red codegree \((10,7,7)\) and \((10,8,8)\).

Every red pair of the six-set has its block mate outside the six-set. A red block inside would leave a universal point of the six-set outside the block to center a sail. The fourteen mates are distinct. Pair uniqueness handles intersecting defining pairs. If two disjoint pairs shared a mate, a universal endpoint of either pair would see the other block in red. Every red pair has a universal endpoint. A universal point sees exactly its five incident mates in red, since it sees both endpoints of any other pair of the six-set and cannot see its mate in red.

Fix two universal points \(x,y\), of red degrees \(a,b\). The five red pairs among the other four core points have five distinct red mates, all blue to both \(x,y\). Their number of common blue neighbors is \(33-2(a+b)+w\), where \(w\) is the red codegree of \(xy\). Thus \(33-2(a+b)+w\ge5\).

Suppose \(x\) has red block degree ten. Every other universal point has red block degree at most eight by the preceding inequality and \(w\le8\). Degree eight forces \(w=8\) and is ruled out by the \((10,8,8)\) exclusion. Degree seven requires \(w\ge6\). Its endpoint degree gives \(w\le7\), and the \((10,7,7)\) exclusion leaves \(w=6\). The confirmed population implication says that if any point has red degree ten, at most one point has red degree six. At least two of the three other universal points, say \(y,z\), therefore have red degree seven and red codegree six with \(x\).

There are thirteen free points outside the six-set and its fourteen mates. The point \(x\) has ten red free neighbors, leaving a set \(U\) of three blue free neighbors. For \(x,y\), the four other core points and the mate of \(xy\) are the only common red neighbors outside the free points. Hence just one of the four red free neighbors of \(y\) is red to \(x\). Its other three red free neighbors exhaust \(U\). The same holds for \(z\). The red pair \(yz\) has at least eight red common neighbors, namely the other four core points, its mate and the three points in \(U\). This contradicts the endpoint codegree bound of seven. Therefore every universal point has red block degree at most nine. The argument also applies after exchanging the colors.

Run from the workspace root to check the population implication in the presence of both color orientations.

~~~powershell
python -I -S evidence/degree-population/atlas33_prereq/check_ten_six_populations.py
~~~

Both the 140-case table and the independently regenerated unrestricted 285-case table give the same five pairs \((N_6,N_{10})\) with \(N_{10}>0\). They are \((0,1),(0,2),(0,3),(0,4),(1,1)\). Using the unrestricted table makes the implication independent of the tighter local block-count bounds.
