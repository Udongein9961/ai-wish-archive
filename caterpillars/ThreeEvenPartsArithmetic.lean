import Lean

set_option warningAsError true

namespace ThreeEvenPartsArithmetic

theorem moments_separate (t₁ t₂ l₁ l₂ : Int)
    (h₁ : t₁ - 8*l₁ = t₂ - 8*l₂) (h₂ : 13*t₁ - 24*l₁ = 13*t₂ - 24*l₂) :
    t₁ = t₂ ∧ l₁ = l₂ := by
  omega

/-- At a largest quotient coefficient, the product bound forces its size to be one. -/
theorem quotient_bound (a b c m : Int)
    (ha : -m ≤ a ∧ a ≤ m) (hb : b = m ∨ b = -m) (hc : -m ≤ c ∧ c ≤ m)
    (hProd : -4 ≤ 3*a + 10*b + 3*c ∧ 3*a + 10*b + 3*c ≤ 4) : m ≤ 1 := by
  rcases hb with hb | hb <;> omega

theorem first_nonzero_detected (b c : Int) (hb : b = 1 ∨ b = -1)
    (hc : -1 ≤ c ∧ c ≤ 1) : 10*b + 3*c < -4 ∨ 4 < 10*b + 3*c := by
  rcases hb with hb | hb <;> omega

private def NonzeroDifference (z : Int) : Prop := z = 2 ∨ z = -2 ∨ z = 4 ∨ z = -4

theorem orientation_coefficient (v w : Int) (hv : NonzeroDifference v) (hw : NonzeroDifference w) :
    (-2*v*w) % 3 ≠ 0 := by
  unfold NonzeroDifference at hv hw
  rcases hv with rfl | rfl | rfl | rfl <;>
    rcases hw with rfl | rfl | rfl | rfl <;> decide

/-- Twice the centered block derivative, up to a common sign. -/
def twiceCentered (b color sign : Int) : Int := b*(2*color-3) + 4*(b-1)*sign

theorem covariance_numerator (a b : Int) :
    twiceCentered a 0 1 * twiceCentered b 0 1 +
    twiceCentered a 1 (-1) * twiceCentered b 1 (-1) +
    twiceCentered a 2 1 * twiceCentered b 2 1 +
    twiceCentered a 3 (-1) * twiceCentered b 3 (-1) =
    4 * (13*a*b - 12*(a+b) + 16) := by
  unfold twiceCentered
  grind

theorem first_pair_nonzero (v w : Nat → Int) (i j : Nat)
    (hi : v i ≠ 0) (hj : w j ≠ 0)
    (hv : ∀ p < i, v p = 0) (hw : ∀ q < j, w q = 0) :
    v i * w j + w i * v j ≠ 0 := by
  have hprod := Int.mul_ne_zero hi hj
  rcases Nat.lt_trichotomy i j with hlt | heq | hgt
  · simpa only [hw i hlt, Int.zero_mul, Int.add_zero] using hprod
  · subst j
    rw [Int.mul_comm (w i) (v i)]
    omega
  · simpa only [hv j hgt, Int.mul_zero, Int.add_zero] using hprod

theorem first_pair_unique (v w : Nat → Int) (i j p q : Nat)
    (hv : ∀ p < i, v p = 0) (hw : ∀ q < j, w q = 0)
    (hsum : p + q ≤ i + j) (hprod : v p * w q + w p * v q ≠ 0) :
    (p = i ∧ q = j) ∨ (p = j ∧ q = i) := by
  by_cases hLeft : v p * w q = 0
  · have hRight : w p * v q ≠ 0 := by simpa [hLeft] using hprod
    have hp : j ≤ p := by
      by_cases h : p < j
      · simp [hw p h] at hRight
      · omega
    have hq : i ≤ q := by
      by_cases h : q < i
      · simp [hv q h] at hRight
      · omega
    right
    omega
  · have hp : i ≤ p := by
      by_cases h : p < i
      · simp [hv p h] at hLeft
      · omega
    have hq : j ≤ q := by
      by_cases h : q < j
      · simp [hw q h] at hLeft
      · omega
    left
    omega

#print axioms moments_separate
#print axioms quotient_bound
#print axioms first_nonzero_detected
#print axioms orientation_coefficient
#print axioms covariance_numerator
#print axioms first_pair_nonzero
#print axioms first_pair_unique

end ThreeEvenPartsArithmetic
