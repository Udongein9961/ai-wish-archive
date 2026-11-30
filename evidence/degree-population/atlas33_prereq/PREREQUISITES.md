# Order-33 geometric prerequisites

The independently verified global own-color pair codegree bound is eight. The missing structural dependencies for the historical eight-side profit proof and the saturated-endpoint atlas are the monochromatic six-clique exclusion, seven-point density at most eighteen, the common-neighborhood forest of a triangle, and bounds on the degrees of the universal vertices of a fourteen-edge six-set. A universal vertex belongs to all five edges from that vertex to the other points of the six-set in the majority color. The codegree-nine exclusion permits monochromatic six-cliques, so it can be used in rebuilding these dependencies.

## Elementary reductions

Suppose \(x,y\) are two vertices of a monochromatic red six-clique with red block degrees \(a,b\) and red codegree \(w\). Their other four clique vertices have six distinct red pair mates, all blue to both \(x,y\). Counting complementary neighborhoods gives \(33-2(a+b)+w\ge6\). Therefore \(a+b\le17\), and in particular two degree-nine vertices cannot occur in the same red six-clique. If a clique has a degree-ten vertex, every other clique vertex has degree at most seven. The unrestricted degree profiles force at least four of those vertices to have degree seven. They would form a four-clique with four common neighbors, exceeding the unrestricted bound of three. [The degree-ten reduction](../../../sail/CLIQUE-SIX-EDGE.md)

Given the monochromatic six-clique exclusion, the seven-point bound follows from the codegree cap. A seven-set with at most two blue edges contains a red six-clique if there are zero or one blue edges, or if both blue edges meet. In the remaining case let the two blue edges be \(xy\) and \(ab\). The five other points are red to both \(x,y\) and span nine red edges. A red pair mate of any of those nine edges cannot be one of the five points, since then \(x\) would see a red block in red. A mate cannot be \(x\) or \(y\), since each red edge has a third point in the five-set red to both endpoints. The nine mates are blue to both \(x,y\). They are distinct. Incident pairs have distinct mates by pair uniqueness. If two disjoint pairs shared a mate, each of their four endpoints would need at least one blue pair to the opposite pair to avoid a red sail. This requires at least two blue cross pairs, exceeding the single blue pair in the five-set. The blue codegree of \(xy\) would be at least nine.

Given the monochromatic six-clique exclusion, a same-color four-clique has at most two common neighbors in its color. Three common red neighbors would have to form a blue triangle. The six distinct red mates of the four-clique pairs are all blue to that triangle, contradicting the unrestricted five-neighbor bound for a monochromatic triangle. Likewise, four mutually blue points within the red common neighborhood of a red triangle would have the three red mates of that triangle’s pairs as common blue neighbors. The same four-clique bound rules this out.

The graph induced by the same-color common neighbors of a monochromatic triangle has at most five vertices. A triangle among them would give six vertices of one color, and a four-cycle would give nineteen same-color edges on seven points. The only remaining possible cycle is an induced five-cycle.

## Checks completed in this directory

The maximum-nine six-clique spectra comprise exactly 5,190 states in 605 five-root groups. All thirteen missing proofbooks were regenerated, checked when written, and independently replayed in a separate process. This used 648,455 RUP additions. The historical edge reduction for two clique roots of degrees nine and eight replayed 31 proofs with 316,746 additions and ten propagation exclusions. The maximum sum specialization at pattern 988777 independently reproduced 242 states, five passing the edge conditions, and rejected all five by the four-signature bound.

The archive for the visible degree pattern 8886 replayed all 61 cases, including three empty projections and 661,355 RUP additions. The cases 888888 and 888887 replayed 510 and 3,505 RUP additions with their propagation exclusions. The earlier audit also replayed 2,086 visible states at degree patterns 888886, 888877, 888866 and 888876. These had 1,733 RUP refutations with 72,412 additions. The repeated-eight spectra replayed all 326 four-root references and 1,169 five-root groups, with 6,489,698 RUP additions. The unique-eight spectra replayed all 35 and 2,305, with 6,717,477 RUP additions. Each new proof was checked by a separate propagation solver before writing it. All twelve independent archive replays then regenerated the formulas and rechecked the additions. At the most difficult group of pattern 876666, covering exactly six full signatures directly gives checked proofs with 846, 3,940, 8,569, 8,857, 11,215 and 5,266 additions. A different formula for the unsplit group also gives a checked proof with 121,989 additions.

For the triangle common-neighborhood five-cycle, the independent matching enumeration gives 4, 34 and 214 labeled configurations and 2, 4 and 7 orbits at zero, one and two coincidences of rim mates. The present 26 proofs replayed with 487,035 additions. All missing parts were regenerated with the historical formulas. The two adjacent-mate books contain 26 traced exclusions with 177,463 additions. The four cyclic-mate books cover 1,200 labeled words in 23 classes and contain 407,525 additions. The full replay comprises 75 records and 1,072,023 RUP additions. The last stage uses the six-clique exclusion and seven-point bound.

The general signed-profile calculation reproduced all 285 profiles and passed its order-27 control. The maximum-seven first sieve reproduced 23,123 survivors of the 59,623 input signatures from a newly generated signature catalog. The catalogs matched the historical tables. The exact LP separation counts for four degree-seven roots and both first and second stages at five degree-seven roots were 114, 625, 599, 127 and 125. The last five signatures with five degree-seven roots replayed with 3,772 RUP additions. The terminal all-seven catalog has 9,160 states. The previously retained point books alone covered 73 of them after restricting to this catalog. A stronger replacement five-root table uses 367 groups with exactly 9,673 possible hidden rows in total. All 367 groups have independently replayed RUP refutations. The four independent index classes cover 2,379, 2,331, 2,256 and 2,194 states with 354,598, 297,010, 300,762 and 310,699 RUP additions respectively.

## Checking the recovered books

The replays here ran with Python 3.14.7 and PySAT 1.9.dev25. The population programs used SciPy 1.18.1 and NumPy 2.5.2.

Run from the project workspace root using a Python environment providing PySAT. For the maximum-nine replay, read the thirteen pattern files named in [SIX-33-PROJECTED-SPECTRA.md](../../../sail/SIX-33-PROJECTED-SPECTRA.md) with the corresponding local `.jsonl.gz` files. The independent catalog audit covers all thirteen at once.

```powershell
python sail/six-nine-audit.py --regenerate --groups
$auditDir = 'evidence/degree-population/atlas33_prereq'
Get-ChildItem $auditDir -Filter 'six-nine-*-blue.jsonl.gz' | ForEach-Object {
    $pattern = $_.Name.Split('-')[2]
    python sail/six-eight-group-proof.py "sail/six-nine-$pattern-groups.json" $_.FullName --replay
}
python sail/clique-six-edge-book.py sail/six-edge-9-8-book.jsonl.gz --replay
python sail/six-eight-four.py --degrees 8886 --catalog sail/six-eight-four-8886.json --book sail/six-eight-four-8886.jsonl.gz --audit --replay
python sail/common-cycle-audit.py
python sail/common-five-cycle.py 33 1 sail/common-five-cycle-33-1.jsonl.gz --replay
python sail/common-five-cycle.py 33 2 sail/common-five-cycle-33-2.jsonl.gz --replay
python sail/common-five-cycle.py 33 0 sail/common-five-cycle-33-0-1.jsonl.gz --split 1 --replay
0..1 | ForEach-Object { python "$auditDir/rebuild_triangle_cycle.py" cubes --slice $_ 2 --replay }
0..3 | ForEach-Object { python "$auditDir/rebuild_triangle_cycle.py" closure --slice $_ 4 --replay }
```

For the remaining max-eight cases, `six_eight_recovery.py` reports the four-root jobs. It can generate them and check coverage and RUP. Use `--one` for the five spectra with one degree-eight root and `--replay --slice INDEX COUNT` for independent replay. The root-group formula generator accepts residue sharding and can strengthen a residual case with the exact red star of a marked point via `--anchor`. The additional population formulas require the exterior red degrees to agree with at least one of the unrestricted signed population rows after removing the six known roots. A further option requires a red supporting block candidate for every red pair in the projection.

In the maximum-seven case, `make_exact_seven_groups.py` reconstructs all assigned hidden rows. Run `recover_seven_terminal.py INDEX --replay` for each index from zero to three. The grouping, selector and marked-star formulas impose necessary conditions for a full host.

The universal-degree exclusions use the covers in [UNIVERSAL-TEN.md](UNIVERSAL-TEN.md) and [UNIVERSAL-NINE.md](UNIVERSAL-NINE.md).
