import Lean

set_option warningAsError true

namespace ElongatedBistarArithmetic

/-- The even-minus-odd distance gap, after dividing by `x²` and multiplying
by `(d+1)² d^m`, with `x = -1/d` and the odd-spine leaf counts `p,s`. -/
def clearedMixedParityGap (d p s : Int) (m : Nat) : Int :=
  p * s * (d + 1)^2 * d^m - d * ((p + s) * (d + 1) - d) -
    (p * (d + 1) - d) * (s * (d + 1) - d)

theorem clearedMixedParityGap_formula (d p s : Int) (m : Nat) :
    clearedMixedParityGap d p s m = p * s * (d + 1)^2 * (d^m - 1) := by
  unfold clearedMixedParityGap
  grind

theorem clearedMixedParityGap_pos (d p s : Int) (m : Nat)
    (hd : 1 < d) (hp : 0 < p) (hs : 0 < s) (hm : 0 < m) :
    0 < clearedMixedParityGap d p s m := by
  have hbase : 0 < d + 1 := by omega
  have hpower : (1 : Int) < d^m := by
    simpa using (Int.pow_lt_pow_of_lt hd hm)
  have hgap : 0 < d^m - 1 := by omega
  rw [clearedMixedParityGap_formula]
  exact Int.mul_pos (Int.mul_pos (Int.mul_pos hp hs) (Int.pow_pos hbase)) hgap

/-- The sum and product determine the endpoint weights up to reversal. -/
theorem equal_endpoints (p s u v : Int) (hSum : p + s = u + v)
    (hProduct : p * s = u * v) :
    (p = u ∧ s = v) ∨ (p = v ∧ s = u) := by
  have hFactor : (p - u) * (p - v) = 0 := by grind
  rcases Int.mul_eq_zero.mp hFactor with hLeft | hRight
  · left
    omega
  · right
    omega

#print axioms clearedMixedParityGap_formula
#print axioms clearedMixedParityGap_pos
#print axioms equal_endpoints

end ElongatedBistarArithmetic
