import Lean

namespace SixDegreeSum

/-- Reduction after the edge analysis: a nine-degree vertex allows only
two eight-degree partners, and a ten-degree vertex is excluded. -/
theorem high_sum_cases (a b c d e f : Nat)
    (hab : b ≤ a) (hbc : c ≤ b) (hcd : d ≤ c) (hde : e ≤ d) (hef : f ≤ e)
    (ha : a ≤ 9) (hb : b ≤ 8) (hnine : a = 9 → d ≤ 7)
    (hs : 47 ≤ a + b + c + d + e + f) :
    a = 8 ∧ b = 8 ∧ c = 8 ∧ d = 8 ∧ e = 8 ∧ (f = 7 ∨ f = 8) := by
  omega

/-- An outside four-signature point has six blue incidences to the private
pair mates. If at most two completions lie on roots and at most one more is
the omitted pair's mate, at least three completions are free points. -/
theorem four_signature_count (rootComps markedComps freeComps : Nat)
    (hroot : rootComps ≤ 2) (hmarked : markedComps ≤ 1)
    (hcover : 6 ≤ rootComps + markedComps + freeComps) : 3 ≤ freeComps := by
  omega

#print axioms high_sum_cases
#print axioms four_signature_count

private def picks (options : List Nat) (next : Nat → List (List Nat)) : List (List Nat) :=
  options.foldr (fun a tail => next a ++ tail) []

private def partners (upper : Nat) : List Nat :=
  ([6, 7, 8] : List Nat).filter (fun a => decide (a ≤ upper))

private def highProfiles : List (List Nat) :=
  picks [6, 7, 8, 9] fun a =>
  picks (partners a) fun b =>
  picks (partners b) fun c =>
  picks (partners (if a = 9 then min c 7 else c)) fun d =>
  picks (partners d) fun e =>
  picks (partners e) fun f =>
  if 47 ≤ a + b + c + d + e + f then [[a, b, c, d, e, f]] else []

set_option maxRecDepth 100000 in
set_option maxHeartbeats 2000000 in
theorem highProfiles_checked :
    highProfiles = [[8, 8, 8, 8, 8, 7], [8, 8, 8, 8, 8, 8]] := by decide

#print axioms highProfiles_checked

end SixDegreeSum
