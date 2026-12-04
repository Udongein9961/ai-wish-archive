import Lean

set_option warningAsError true

namespace EvenMarkedSignedArithmetic

theorem local_projection (a c s h : Int) (hv : 2*h = 2*c-3+s) (hs : s*s = 1) :
    a*(2*c-3)+4*(a-1)*s = 2*a*h+(3*a-4)*s ∧
    (6-4*c)*s-4 = -2-4*h*s := by
  have ha := congrArg (fun v : Int => a*v) hv
  have hsign := congrArg (fun v : Int => 2*s*v) hv
  grind

theorem separated_thirteen (d : Int) (hd : 1 ≤ d) :
    0 < 70956*d*d + 129912*d - 4896 ∧
    0 < 70956*d*d + 118344*d - 34144 := by
  have hd2 : 0 ≤ 70956*d*d :=
    Int.mul_nonneg (Int.mul_nonneg (by decide) (by omega)) (by omega)
  omega

theorem reverse_twenty_margin (d : Int) (hd : 1 ≤ d) :
    0 < 33146172*d*d + 61712880*d - 40457504 := by
  have hd2 : 0 ≤ 33146172*d*d :=
    Int.mul_nonneg (Int.mul_nonneg (by decide) (by omega)) (by omega)
  omega

theorem reverse_twenty_large_part (d : Int) (hd : 5 ≤ d) :
    -11048724*d*d + 8395320*d + 90870176 < 0 := by
  have hsign : -11048724*d ≤ 0 :=
    Int.mul_nonpos_of_nonpos_of_nonneg (by decide) (by omega)
  have h := Int.mul_le_mul_of_nonpos_left hsign hd
  have hexpand : -11048724*d*5 = -55243620*d := by grind
  omega

theorem exceptional_mod_three :
    (19997057 : Int) % 3 = 2 ∧ (18156773 : Int) % 3 = 2 ∧
      1840284 < 3 * (1013748 : Int) := by decide

/-- Distinct nonnegative mirror multiplicities remain distinct modulo three. -/
theorem mirror_multiplicity (m n : Int) (hm : 0 ≤ m ∧ m ≤ 2)
    (hn : 0 ≤ n ∧ n ≤ 2) (heq : (-19*m) % 3 = (-19*n) % 3) : m = n := by
  omega

theorem balanced_grid_exponent (h m d s v : Nat)
    (hm : h < 2*m) (hd : h ≤ 2*d) (hv : v < s) :
    h+2+v < m+1+d+s := by
  omega

theorem matched_sum_and_product (x y z : Int)
    (h : x*(y+z-x) = y*z) : x=y ∨ x=z := by
  have hprod : (x-y)*(x-z) = 0 := by grind
  rcases Int.mul_eq_zero.mp hprod with hxy | hxz
  · exact Or.inl (by omega)
  · exact Or.inr (by omega)

#print axioms local_projection
#print axioms separated_thirteen
#print axioms reverse_twenty_margin
#print axioms reverse_twenty_large_part
#print axioms exceptional_mod_three
#print axioms mirror_multiplicity
#print axioms balanced_grid_exponent
#print axioms matched_sum_and_product

end EvenMarkedSignedArithmetic
