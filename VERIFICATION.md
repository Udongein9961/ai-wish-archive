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
