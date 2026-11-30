import Lean

set_option warningAsError true

namespace SixSpineDegreeFourArithmetic

def countZeros (a : Nat) (b c d e : Nat) (f : Nat) : Nat :=
  [a,b,c,d,e,f].count 0

theorem two_interior_nonadjacent (a b c d e f : Nat)
    (ha : 1 ≤ a) (hf : 1 ≤ f) (h : countZeros a b c d e f = 2)
    (bc : b ≠ 0 ∨ c ≠ 0) (cd : c ≠ 0 ∨ d ≠ 0) (de : d ≠ 0 ∨ e ≠ 0) :
    (b = 0 ∧ d = 0) ∨ (b = 0 ∧ e = 0) ∨ (c = 0 ∧ e = 0) := by
  have hA : a ≠ 0 := by omega
  have hF : f ≠ 0 := by omega
  by_cases hb : b = 0 <;> by_cases hc : c = 0 <;>
    by_cases hd : d = 0 <;> by_cases he : e = 0 <;>
    simp_all [countZeros, List.count]

theorem center_difference_not_integral (u v : Int) :
    -1 + 2*u - 2*v ≠ 0 := by omega

theorem residue_representation (a : Int) (ha : a ≥ 6) :
    ∃ r n : Int, 6 ≤ r ∧ r ≤ 17 ∧ 0 ≤ n ∧ a = r+12*n := by
  refine ⟨6+(a-6)%12,(a-6)/12,?_⟩
  omega

#print axioms two_interior_nonadjacent
#print axioms center_difference_not_integral
#print axioms residue_representation

end SixSpineDegreeFourArithmetic
