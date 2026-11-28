# Verification receipt

The following checks were rerun from this release directory on 28 November 2026. Every command exited with status zero.

| Check | Result |
| --- | --- |
| `python -S sail/balanced-root.py --replay` | Reconstructed 14,167 columns. Applied 1,913 integer row weights. Maximum column coefficient 140 and target 1,000,000,000. |
| `node sail/upper.cjs` | Enumerated 2,808, 84,240, and 2,352,240 sails at orders 27, 81, and 243. The respective monochromatic counts were 0, 3,888, and 141,912. |
| `node sail/check.cjs` | Tested the incidence formulas in 4,272 colorings: all 128 at order 7, all 4,096 at order 9, and 16 each at orders 39, 81, and 127 on the specified hosts. |
| Lean 4.8.0, commit `df668f00e6c0` | `Order39.lean`, `Order37Balance.lean`, `Order37Certificate.lean`, and `Quotient.lean` compiled from source. |

The three Lean arithmetic modules reported their dependencies among `propext`, `Classical.choice`, and `Quot.sound`. The finite quotient-count theorem reported an empty axiom list. The written proofs establish how the arithmetic hypotheses and certificate matrix arise from a Steiner triple system. The matrix and its weighted columns are evaluated by the exact Python replay.
