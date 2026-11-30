# Verification receipt

The following checks passed from the repository root on 28 November 2026.

| Check | Result |
| --- | --- |
| `python -S sail/balanced-root.py --replay` | Reconstructed 14,167 columns. Applied 1,913 integer row weights. Maximum column coefficient 140 and target 1,000,000,000. |
| `python -O -S sail/balanced-root.py --replay` | Reproduced the same result with Python optimization enabled. |
| `node sail/upper.cjs` | Enumerated 2,808, 84,240, and 2,352,240 sails at orders 27, 81, and 243. The respective monochromatic counts were 0, 3,888, and 141,912. |
| `node sail/check.cjs` | Tested the incidence formulas in 4,272 colorings: all 128 at order 7, all 4,096 at order 9, and 16 each at orders 39, 81, and 127 on the specified hosts. |
| Lean 4.8.0, commit `df668f00e6c0` | `Bounds.lean`, `Order39.lean`, `Order37Balance.lean`, `Order37Certificate.lean`, and `Quotient.lean` compiled from source. |

The replay checker exited with status 1 for each of six invalid certificates in both Python modes. The cases covered an insufficient root-mass weight, an unknown row, a fractional weight, a Boolean weight, a missing root-mass weight, and a JSON array in place of an object.

The four Lean arithmetic modules reported their dependencies among `propext`, `Classical.choice`, and `Quot.sound`. The finite quotient-count theorem reported an empty axiom list. The written proofs establish how the arithmetic hypotheses and certificate matrix arise from a Steiner triple system. The matrix and its weighted columns are evaluated by the exact Python replay.

## Current reproduction

Run from the repository root. Replay uses the Python standard library and exact integers. The search branch loads the optional numerical dependencies and local search paths.

```text
python -I -S sail/balanced-root.py --replay
python -I -O -S sail/balanced-root.py --replay
python -S sail/balanced-root.py --replay
```

On 1 December 2026 each command reconstructed 14,167 columns, used 1,913 integer weights and reported maximum column coefficient 140 and root-mass weight 1,000,000,000. All three passed from a temporary copy containing test modules with standard-library names in both search dependency directories. In each mode the temporary replayer rejected insufficient weight, an unknown row, a noninteger weight and a missing root-mass weight. The official certificate retained SHA-256 `6a9424a6531269940df44679b80f43e5cd7a31b1f4cfda57847d857553db7465`.

## Degree-population supplement

| Check | Result |
| --- | --- |
| Order 31 population screens | 998 initial rows. The first stage checked 232 empty models and 683 exact integer separators, retaining 83. The second checked 38 exact separators, retaining 45. The exceptional-row certificate then checked 1,600 columns, 255 Gram rows and integer margin 355,476,979,730. |
| Order 31 geometric branches | All 40 corrected saturated-eight representatives passed exact construction and separation checks. All 104 seven-side cases passed with 109 packing-family nodes. The six-clique branch checked 2,132 RUP refutations with 10,030,946 additions and nine exact capacity exclusions, covering all 2,141 projections. |
| Order 33 population screen | 1,120 initial rows, 339 empty models and 753 integer separators, retaining 28. The balanced and 18-eights/15-nines distributions were excluded separately. |
| Order 33 terminal signings | All 24 signings were independently replayed. The cover checked 417,506 outer RUP additions and 299 deletion-orbit exclusions, including 379,935 nested crossing RUP additions. |

The proof guides give the admissible host assumptions, exact formulas, data hashes and commands. The degree-population certificates use Python and independent unit propagation. [Order 31](evidence/degree-population/ORDER31-REPLAY.md) · [Order 33](evidence/degree-population/ORDER33-REPLAY.md) · [Asset checksums](evidence/degree-population/ASSETS.md)
