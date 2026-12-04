import Lean

set_option warningAsError true

namespace TwoHeavySpineMarkersArithmetic

theorem adjacent_budget (cap outside deriv gap : Nat)
    (hg : 69*cap + 2097 ≤ gap) (ho : outside ≤ 69*cap + 72) (hd : deriv ≤ 253) :
    outside + 8*deriv < gap := by
  omega

theorem value_cross (x y : Int) :
    (1+3*x)*(1-y) - (1+3*y)*(1-x) = 4*(x-y) := by
  grind

theorem derivative_cross (z s v : Int) :
    (v+2*z*s)*(1-z) - (v-2*z*s)*(1+3*z) = 4*z*((1+z)*s-v) := by
  grind

theorem zero_total (u : Int) (hmod : u % 3 = 0) (hl : -3 < u) (hu : u < 3) : u = 0 := by
  omega

def signedTernary : List Int → Int
  | [] => 0
  | low :: high => low - 3 * signedTernary high

theorem signed_ternary_zero (digits : List Int)
    (hbound : ∀ d ∈ digits, -2 ≤ d ∧ d ≤ 2) (hz : signedTernary digits = 0) :
    ∀ d ∈ digits, d = 0 := by
  induction digits with
  | nil => simp
  | cons low high ih =>
      have bound := hbound low (by simp)
      have highBound : ∀ d ∈ high, -2 ≤ d ∧ d ≤ 2 := fun d hd => hbound d (by simp [hd])
      simp only [signedTernary] at hz
      have lowZero : low = 0 := by omega
      have highZero : signedTernary high = 0 := by omega
      intro d hd
      rw [List.mem_cons] at hd
      rcases hd with h | h
      · rwa [h]
      · exact ih highBound highZero d h

theorem common_row_cross (a a' b b' r r' : Rat)
    (h : a*r = a'*r') (k : b*r = b'*r') (hn : r' ≠ 0) : a'*b = b'*a := by
  have product : (a'*b)*r' = (b'*a)*r' := calc
    (a'*b)*r' = (a'*r')*b := by rw [Rat.mul_assoc, Rat.mul_comm b r', ← Rat.mul_assoc]
    _ = (a*r)*b := by rw [h]
    _ = (b*r)*a := by rw [Rat.mul_assoc, Rat.mul_comm a, Rat.mul_comm r b]
    _ = (b'*r')*a := by rw [k]
    _ = (b'*a)*r' := by rw [Rat.mul_assoc, Rat.mul_comm r' a, ← Rat.mul_assoc]
  have cancel := congrArg (fun x : Rat => x * (r')⁻¹) product
  simpa only [Rat.mul_assoc, Rat.mul_inv_cancel r' hn, Rat.mul_one] using cancel

def leadingData (a b i j : Nat) : Nat × Nat :=
  let colors := List.range 4
  let weights := colors.flatMap fun r =>
    (colors.filter fun s => r != i && s != j && r != s).map fun s =>
      (if r = 0 then a else r) + (if s = 0 then b else s)
  let order := weights.foldl Nat.min 7
  (order, weights.count order)

def leadingCross (a b i j : Nat) : Int × Nat × Nat :=
  let (x, w, y, z) := (leadingData a b i j, leadingData a b 0 0,
    leadingData a b i 0, leadingData a b 0 j)
  let num := x.2 * w.2
  let den := y.2 * z.2
  let common := num.gcd den
  ((x.1 : Int) + w.1 - y.1 - z.1, num / common, den / common)

def clippedCrossSignatures : List ((Int × Nat × Nat) × (Int × Nat × Nat)) :=
  (List.range 4).flatMap fun a =>
    (List.range 4).map fun b => (leadingCross a b 1 2, leadingCross a b 2 1)

theorem clipped_signatures_distinct : clippedCrossSignatures.Nodup := by
  decide

#print axioms adjacent_budget
#print axioms value_cross
#print axioms derivative_cross
#print axioms zero_total
#print axioms signed_ternary_zero
#print axioms common_row_cross
#print axioms clipped_signatures_distinct

end TwoHeavySpineMarkersArithmetic
