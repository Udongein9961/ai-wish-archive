import Std

set_option warningAsError true

namespace SixSpineIsolatedMinimumArithmetic

theorem valuationBudget (rank triangular offsets : Nat)
    (hr : rank ≤ 16) (ht : triangular ≤ 120) (ho : offsets ≤ 24) :
    rank - 1 + 3 * triangular + offsets < 400 := by omega

theorem recoverMinimum (m m' t s d : Int)
    (hm : 10 ≤ m) (h : m ≤ m') (hg : m' ≤ m+3)
    (hthird : (m'-m)*(m+m'+2*(t-s)+3) = 0)
    (hsecond : d*(t-s) = 4*(m'-m)) : m=m' := by
  by_cases heq : m=m'
  · exact heq
  have hlt : 0 < m'-m := by omega
  have hc : m+m'+2*(t-s)+3 = 0 :=
    (Int.mul_eq_zero.mp hthird).resolve_left (by omega)
  have hs : t-s < -4*(m'-m) := by omega
  have hd : d ≤ -1 := by
    by_cases hn : 0 ≤ d
    · have hz : d*(t-s) ≤ 0 :=
        Int.mul_nonpos_of_nonneg_of_nonpos hn (by omega)
      omega
    · omega
  have hv := Int.mul_le_mul_of_nonpos_right hd (show t-s ≤ 0 by omega)
  omega

theorem mixInterior (m c d e l d' k : Int)
    (hl : l = m+c+e) (hx : k = l+m+e+d) (hy : k = 2*l-m+d') :
    d'-m = d-c := by omega

#print axioms valuationBudget
#print axioms recoverMinimum
#print axioms mixInterior

end SixSpineIsolatedMinimumArithmetic
