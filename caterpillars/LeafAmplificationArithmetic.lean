import Lean

set_option warningAsError true

namespace LeafAmplificationArithmetic

/-- The color count and label sum occupy different positions in the encoded sum. -/
theorem decode_color (K s n : Nat) (hn : n < K) :
    (K*s+n) / K = s ∧ (K*s+n) % K = n := by
  have hK : 0 < K := by omega
  constructor
  · rw [Nat.mul_add_div hK, Nat.div_eq_of_lt hn, Nat.add_zero]
  · simp [Nat.mod_eq_of_lt hn]

theorem order_recovers_skeleton (lambda n s : Nat) (h : n < lambda) :
    (n + lambda*((n+1)*s+n)) % lambda = n := by
  simp [Nat.mod_eq_of_lt h]

/-- When the other colors are fixed, the remaining q-powers are distinct. -/
theorem ordered_q_powers (lambda m K s t x y : Int) (hLambda : m < lambda) (hm : 0 ≤ m)
    (hx : 0 ≤ x ∧ x < K) (hy : 0 ≤ y ∧ y < K)
    (h : K*s+x < K*t+y) :
    lambda*(K*s+x)-m*x < lambda*(K*t+y)-m*y := by
  have hGap : 0 < (K*t+y)-(K*s+x) := by omega
  by_cases hn : y ≤ x
  · have hA := Int.mul_pos (show 0 < lambda by omega) hGap
    have hB := Int.mul_nonneg hm (show 0 ≤ x-y by omega)
    grind
  · have hST : s ≤ t := by
      by_cases hst : s ≤ t
      · exact hst
      · have hD := Int.mul_le_mul_of_nonneg_left (show 1 ≤ s-t by omega) (show 0 ≤ K by omega)
        have hK : K ≤ K*(s-t) := by simpa using hD
        grind
    have hTag := Int.mul_nonneg (show 0 ≤ K by omega) (show 0 ≤ t-s by omega)
    have hB := Int.mul_nonneg hm (show 0 ≤ K*(t-s) from hTag)
    have hA := Int.mul_pos (show 0 < lambda-m by omega) hGap
    grind

/-- The two Wronskian degree bounds exclude the required gap. -/
theorem incompatible_degree_bounds (sumDeg D d maxDeg W delta lambda : Int)
    (lower : sumDeg-D*d ≤ W) (upper : W ≤ sumDeg-maxDeg-D)
    (gap : delta*lambda ≤ maxDeg) (threshold : (d-1)*D < delta*lambda) : False := by
  grind

/-- The component count from the number of remaining vertices and edges. -/
theorem remove_two_vertices (n du dv adjacent : Int) :
    (n-2)-((n-1)-(du+dv-adjacent)) = du+dv-1-adjacent := by
  omega

#print axioms decode_color
#print axioms order_recovers_skeleton
#print axioms ordered_q_powers
#print axioms incompatible_degree_bounds
#print axioms remove_two_vertices

end LeafAmplificationArithmetic
