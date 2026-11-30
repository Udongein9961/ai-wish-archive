# The two remaining universal nine-nine edge graphs

Red is the majority color on the hypothetical fourteen-edge six-set. The universal roots \(x,y\) have red degree nine. Their red codegree is eight, since the five red mates of the other four vertices' pairs are blue to both and \(33-2(9+9)+w\ge5\). Their ordinary common red neighbors form a seven-point graph after the mate of \(xy\) is removed. These last two graph indices in the order-33 capacity-five catalog are 38 and 42. Their adjacency bit rows are \((68,36,3,112,104,26,25)\) and \((96,88,56,22,14,69,35)\).

The graph on the ordinary common red neighbors has a unique induced four-point five-edge set. Its universal vertices are \(a,b\), and its unique blue pair is \(uv\). The other three ordinary common neighbors form the set \(H\). After the full six-set and its fourteen distinct red mates are removed, there are thirteen free points. Each of \(x,y\) sees eight of those points in red. Exactly three free points are red to both, namely \(H\). The other ten free points split between \(X\), red to \(x\) only, and \(Y\), red to \(y\) only. Both have size five.

All residual red blocks of \(a\) and \(b\) have both their other vertices in the free points. These blocks cannot meet \(H\). A second endpoint lies in the red neighborhood of at least one of \(x,y\), and each of those roots sees the universal center in red. The same sail rule prohibits two endpoints from either \(X\) or \(Y\). If \(a\) has red degree \(d_a\), its \(d_a-5\) residual red blocks therefore give exactly \(d_a-5\) red neighbors in each of \(X,Y\). Then the common red neighbors of \(x,a\) are the four other core points, the mate of \(xa\) and those \(d_a-5\) vertices in \(X\). This makes their red codegree \(d_a\), hence \(d_a\le8\). Likewise \(d_b\le8\). The ordinary graph admits the transposition of \(a,b\) with all other vertices fixed, so an order \(d_a\le d_b\) suffices. The six degree pairs are \((6,6),(6,7),(6,8),(7,7),(7,8),(8,8)\) for each graph.

The blue codegree of \(uv\) is at least seven. Its common blue neighbors include the six distinct red mates of all pairs of the four universal vertices and one point of \(H\) which has two blue edges to \(u,v\) in both graphs. Thus \(u,v\) each have blue degree at least seven and red degree at most nine.

The host formula fixes the ordinary common-neighbor graph and the full red stars of \(x,y\), with the stated bounds and the necessary equality of the red neighbor counts on the two five-point sets for \(a,b\). It enforces the 140 verified populations in both orientations. The cases vary the red degrees of \(a,b\), and each formula includes every possible blue block mate of \(uv\). Relabeling \(a,b\) before normalizing the marked exterior mates ensures every possible host belongs to one of the six degree pairs for its ordinary graph. The formula uses the known global own-color codegree cap, the six-clique exclusion, and the resulting seven-point density and common-clique-neighbor bounds.

For the degree pairs \((7,7)\) and \((7,8)\), the red neighbors of \(a\) in \(X\) form a two-subset of \(X\). The three mates of the pairs from \(x\) to \(H\) already have labels in \(X\). The other two points of \(X\) share a red block through \(x\). These two labels are interchangeable while the ordinary graph and the marked exterior mates retain their labels. Among the ten two-subsets of \(X\), seven represent the possible choices up to that interchange. The formula for each choice fixes the red and blue pairs from \(a\) to \(X\).

All 36 cases yield contradictions. Four are direct propagation contradictions. The 32 Boolean refutations contain 295,857 RUP additions, with 117,553 for graph 38 and 178,304 for graph 42. Every case passed a separate replay from the saved proof and the regenerated formula.

~~~powershell
$auditDir = 'evidence/degree-population/atlas33_prereq'
38,42 | ForEach-Object {
    $graph = $_
    0,1,2,5 | ForEach-Object { python "$auditDir/rebuild_nine_four_roots.py" $graph $_ --replay }
    3,4 | ForEach-Object {
        $degreeIndex = $_
        0..6 | ForEach-Object {
            python "$auditDir/rebuild_nine_four_roots.py" $graph $degreeIndex --row $_ --replay
        }
    }
}
~~~
