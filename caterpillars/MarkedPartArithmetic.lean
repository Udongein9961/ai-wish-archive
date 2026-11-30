import Lean

set_option warningAsError true

namespace MarkedPartArithmetic

/-- Integer form of the first derivative for an odd marked part. -/
def oddDerivative (c k : Int) (l r : Nat) : Int :=
  c * (-3 : Int)^(l+r) - k * ((-3 : Int)^l + (-3 : Int)^r)

private theorem power_mod_three (n : Nat) (hn : 0 < n) : (-3 : Int)^n % 3 = 0 := by
  cases n with
  | zero => omega
  | succ n =>
    rw [Int.pow_succ, Int.mul_emod]
    simp

/-- After taking out the smaller power of 3, the quotient is a unit modulo 3. -/
theorem outer_distance (c k : Int) (l r : Nat) (hlr : l ≤ r) (hr : 0 < r)
    (hk : k % 3 = 1) :
    let u := c * (-3 : Int)^r - k * (1 + (-3 : Int)^(r-l))
    oddDerivative c k l r = (-3 : Int)^l * u ∧ u % 3 ≠ 0 := by
  dsimp only
  constructor
  · have hPow : (-3 : Int)^r = (-3 : Int)^l * (-3 : Int)^(r-l) := by
      calc
        (-3 : Int)^r = (-3 : Int)^(l+(r-l)) := by congr 1; omega
        _ = _ := Int.pow_add ..
    unfold oddDerivative
    rw [Int.pow_add, hPow]
    grind
  · rw [Int.sub_emod, Int.mul_emod c, power_mod_three r hr, Int.mul_emod k, hk, Int.add_emod]
    by_cases h : r = l
    · simp [h]
    · rw [power_mod_three (r-l) (by omega)]
      simp

/-- After removing the term from the nearer end, the other distance is encoded likewise. -/
theorem inner_distance (c k : Int) (l r : Nat) (hl : 0 < l) (hk : k % 3 = 1) :
    let u := c * (-3 : Int)^l - k
    oddDerivative c k l r + k * (-3 : Int)^l = (-3 : Int)^r * u ∧ u % 3 ≠ 0 := by
  dsimp only
  constructor
  · unfold oddDerivative
    rw [Int.pow_add]
    grind
  · rw [Int.sub_emod, Int.mul_emod, power_mod_three l hl, hk]
    simp

#print axioms outer_distance
#print axioms inner_distance

end MarkedPartArithmetic
