# No monochromatic six-clique at order 33

**In a sail-free block-bicolored Steiner triple system of order 33 neither color contains a six-clique in the pair graph.** The pair graph colors each pair by its unique containing triple. The earlier maximum-seven, degree-ten and multiple-degree-nine exclusions are used here. The degree-nine and repeated-eight sections leave one degree-eight vertex and five degree-six or degree-seven vertices, with at least one seven. The final section excludes all five remaining patterns. [Maximum-seven exclusion](SIX-SEVEN-BLUE.md) · [Degree-ten and nine–nine edge exclusions](CLIQUE-SIX-EDGE.md) · [Degree profiles](NEIGHBOR-TYPES.md)

## Full six-column signature states

Fix the clique color red. Its fifteen root-pair mates are distinct exterior points, each red to just its two defining roots. Record the red root neighbors of the twelve remaining free points as a multiset of six-bit masks. The restriction to partial columns uses the root degree, pair codegree, triple and four-set common-neighbor bounds, and the exact matching at each visible root. A size-four mask must have at least three free points covering its two omitted roots. When at most one root has degree above eight, at least one omitted root has degree at most eight. The codegree bound then gives at most three such free points, so equality holds and all three must be blue to the size-four point. Its fourth compulsory exterior blue neighbor is the pair mate of its two omitted roots. [Signature geometry](SIX-HIGH-SUM.md) · [Five-root encoding](SIX-EIGHT-VIEWS.md)

For a fixed ordered degree pattern, each state is taken up to permutations of the twelve free labels and permutations of equal-degree roots. To group complete states, delete any one root, sort the remaining masks and canonically order the visible roots within degree classes. In each selected group regenerate **all** hidden rows whose complete six-column orbit belongs to its assigned set. The Boolean formula contains one selector per such row and their disjunction. A genuine host produces an assignment to the formula of the group holding its orbit. Different groups may use different visible coordinates. The audited state sets form an exact partition even when the projections have geometric overlap. Grouping · [Orbit and formula regeneration](six-eight-group-proof.py)

The encoding selects every blue block and every red root block. For each exterior blue pair it chooses exactly one blue covering block. Each designated exterior block sees every root in the opposite color on at least one incidence, and at each exterior point outside a selected block at least one incidence has the opposite color. The red root blocks pair the remaining red neighbors at each root. For some four-root formulas we also select red blocks at designated private anchors. All these constraints are necessary for a full colored system. On the known order-27 example, assigning the edge and block variables of the encodings directly from the actual design succeeds in both color orientations. [Projection and fixed-host control](six-seven-blue-cnf.py) · [Two-hidden-root control](six-seven-two-hidden.py)

## A degree-nine root

A degree-nine root has at most two neighbors of own-color degree eight. For each such root the free common neighbors number two or three, see only these two roots in red, and at most one of the two pairs can have only two such neighbors. Apply these edge restrictions and the necessary size-four test to the unrestricted maximum-nine catalog. Independently regenerating the locally admissible states in every surviving degree pattern by labeled subsets reproduces the source orbits. Across the allowable degree patterns exactly 5,190 states survive the further tests. Dividing them among five-root projections gives 605 groups. Each is inconsistent. [Edge argument](CLIQUE-SIX-EDGE.md) · [Source catalog](six-general-33-max9.json) · Geometry tests · [Independent enumeration and proof replay](six-nine-audit.py)

The Glucose proofs were checked as each was emitted, then independently replayed by regenerating each formula and checking every RUP step by MiniSat unit propagation. The entire second replay comprised 648,455 additions. The group counts, in decreasing degree-pattern order within each row below, give a check on coverage.

Two of the actual group refutations also have direct, axiom-free Lean 4.8 proofs. For group 90 of pattern 977776 the contradiction uses 50 original clauses of a 79,746-clause formula. For group 52 of pattern 987766 it uses 28 of 78,142. The extractor rebuilds each full projection, locates a unit conflict, traces its dependencies back to original clause indices and exports ordinary disjunction eliminations. Lean checks the contradictions for arbitrary propositional interpretations of the original variable numbers. Both theorems have empty axiom lists. [Generated Lean proofs](SixNineUnitCore.lean) · Independent core extraction and source verification

| Pattern | Groups | Pattern | Groups | Pattern | Groups |
|---|---:|---|---:|---|---:|
| 988776 | 4 | 988766 | 14 | 988666 | 12 |
| 987777 | 19 | 987776 | 41 | 987766 | 55 |
| 987666 | 31 | 986666 | 16 | 977777 | 57 |
| 977776 | 95 | 977766 | 127 | 977666 | 86 |
| 976666 | 48 | | | | |

## Repeated degree-eight roots

The cases with at least four eights, and those with three eights and at least one six, have separate proofs. For the remaining patterns construct all admissible five-column prefixes, extend each by the sixth, apply the four-signature test and canonicalize all six coordinates. A labeled-subset implementation regenerated the rows and all assignments independently. First assign a state to a certified four-root projection when both hidden degrees are at most seven and all restrictions of that projection apply. Allocate each remaining state to a five-root group as above. The table records two disjoint parts of the partition. [Earlier degree-eight cases](SIX-EIGHT-VIEWS.md) · Four-root assignment · [Independent labeled-row check](six-eight-group-audit.py)

| Degree pattern | Distinct full states | Assigned to four-root proofs | Remaining five-root groups |
|---|---:|---:|---:|
| 888777 | 15,301 | 13,992 | 177 |
| 887777 | 24,406 | 16,322 | 574 |
| 887776 | 32,643 | 27,931 | 356 |
| 887766 | 16,603 | 15,946 | 62 |
| 887666 | 4,125 | 4,125 | 0 |
| 886666 | 592 | 592 | 0 |

All groups in the table have checked refutations. The frozen archive deduplicates shared four-root proofs. It contains 326 four-root records and 1,169 five-root records with 6,654,737 RUP additions. A four-root record can also cite the empty-extension obstruction for a free point red to all four visible roots. Verification reprojects each assigned full state in its own coordinates and tests the assumptions of its particular four-root proof. [Frozen archive](../evidence/degree-population/ORDER33-REPLAY.md#six-cliques) · [Collector and replay](six-eight-spectrum.py)


## A unique degree-eight root

At most four points in the whole system have own-color degree six, by the signed population list. The remaining patterns therefore contain one to five degree-seven roots. Every free signature has size at most three. Indeed, a four-signature would require both omitted roots to have degree at least eight. Apply the same four- and five-root projection procedure to these five degree patterns. The labeled six-coordinate enumerator independently recovered all 77,595 distinct states and verified the assignment of each state to its indicated projection. The rows include arbitrary exterior degrees in the general range.

| Degree pattern | Admissible labeled-position extensions of the prefixes | Distinct full states | Assigned to four-root proofs | Remaining five-root groups |
|---|---:|---:|---:|---:|
| 877777 | 116,617 | 21,446 | 7,702 | 673 |
| 877776 | 33,476 | 30,368 | 11,743 | 773 |
| 877766 | 36,370 | 18,193 | 5,880 | 540 |
| 877666 | 18,606 | 6,187 | 1,433 | 248 |
| 876666 | 5,412 | 1,401 | 159 | 71 |

Every row is completely covered. The 35 shared four-root records and 2,305 five-root records contain 6,872,280 RUP additions, checked against their formulas before archiving. The second pass over this frozen file regenerated every projected formula. Its six shards each covered 390 records, replaying 1,254,199, 1,087,084, 1,077,232, 1,154,973, 974,800 and 1,323,992 additions respectively. The archive occupies 148,445,152 bytes and its SHA-256 is `ec390018ee081ccfc29ec63a66c73c9a85b6953bc0faa0d7e0c6f102663b90cb`. [Frozen unique-eight archive](../evidence/degree-population/ORDER33-REPLAY.md#six-cliques) · [Replay and partition checks](six-eight-spectrum.py) · [Lean arithmetic for signature saturation](SixEightViews.lean)

[Replay the two degree-eight branch covers](../evidence/degree-population/ORDER33-REPLAY.md#six-cliques).
