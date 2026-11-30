import Lean

namespace Sail.SixSevenBlue

/-- Distinct private-pair completions would need six places among five. -/
theorem fourSignatureContradiction (atRoot exterior commonFree : Nat)
    (hcover : 6 ≤ atRoot + exterior) (hroot : atRoot ≤ 2)
    (hout : exterior ≤ 1 + commonFree) (hpair : 5 + commonFree ≤ 7) : False := by
  omega

/-- The same-signature argument for two equal three-element signatures. -/
theorem someRootCompletion (atRoot exterior commonFree : Nat)
    (hcover : 3 ≤ atRoot + exterior) (hout : exterior ≤ commonFree)
    (hpair : 5 + commonFree ≤ 7) : 0 < atRoot := by
  omega

/-- An exterior point of signature size s sees one rooted blue block per missing root. -/
theorem exteriorIncidence (r s wholly rooted : Nat)
    (hr : rooted + s = 6) (h : wholly + rooted + r = 16) :
    wholly + r = 10 + s := by omega

/-- Counting the exterior blocks by subtracting all the rooted ones. -/
theorem exteriorTotal (externalBlue rootBlue totalRed sumRootRed sumRed : Nat)
    (htotal : externalBlue + rootBlue + totalRed = 176)
    (hroot : rootBlue + sumRootRed = 96) (hred : sumRed = 3 * totalRed) :
    3 * externalBlue + sumRed = 240 + 3 * sumRootRed := by omega

/-- If each exterior block covers all roots in Q, its sum of multiplicities
    is at least |Q|. The list records that sum on each selected block. -/
theorem rootCover (hits : List Nat) (q : Nat) (h : ∀ w ∈ hits, q ≤ w) :
    q * hits.length ≤ hits.foldr (· + ·) 0 := by
  induction hits with
  | nil => simp
  | cons w tail ih =>
    have a : q ≤ w := h w (by simp)
    have b := ih (fun z hz => h z (by simp [hz]))
    simp only [List.length_cons, List.foldr, Nat.mul_succ]
    omega

/-- For a red pair from a root to an exterior point, express the bound at
    the exterior endpoint using only its outside blue adjacencies. -/
theorem exteriorRedEndpoint (t width s redsToRed bluesToRed bluesToBlue redGroup r : Nat)
    (hg : redsToRed + bluesToRed = redGroup)
    (hd : 2*r + width + bluesToRed + bluesToBlue = 2*t+s) (hs : 1 ≤ s) :
    s - 1 + redsToRed ≤ r ↔
      redsToRed + bluesToBlue + redGroup + width + s ≤ 2*t+2 := by omega

theorem exteriorBlueEndpoint (width s redsToRed bluesToRed bluesToBlue redGroup b : Nat)
    (hg : redsToRed + bluesToRed = redGroup)
    (hd : 2*b + s = width + bluesToRed + bluesToBlue) :
    bluesToBlue ≤ b ↔ redsToRed + bluesToBlue + s ≤ width + redGroup := by omega

#print axioms fourSignatureContradiction
#print axioms someRootCompletion
#print axioms exteriorIncidence
#print axioms exteriorTotal
#print axioms rootCover
#print axioms exteriorRedEndpoint
#print axioms exteriorBlueEndpoint

end Sail.SixSevenBlue
