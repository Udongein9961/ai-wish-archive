import Std

set_option warningAsError true

namespace SixSpineDegreeNineThreeLeafEndpoint

theorem oddSlope (t A B K h h' : Int)
    (ht : t % 2 = 0) (hB : B % 2 = 1) (hK : K % 2 = 0)
    (heq : (t-154*A+171*B-5*K)*(h'-h)=0) : h'=h := by
  rcases Int.mul_eq_zero.mp heq with he | he <;> omega

theorem signedCenter (z L r : Int) (hz : 4 ≤ z.natAbs)
    (hL : L % 2 = 1) (hr : r.natAbs ≤ 2) : z*L+r ≠ 0 := by
  intro h
  have hn : L.natAbs ≠ 0 := by
    intro hzero
    have : L = 0 := Int.natAbs_eq_zero.mp hzero
    omega
  have hmul : 4 ≤ (z*L).natAbs := by
    rw [Int.natAbs_mul]
    have : 1 ≤ L.natAbs := by omega
    simpa using Nat.mul_le_mul hz this
  have heq : z*L = -r := by omega
  rw [heq, Int.natAbs_neg] at hmul
  omega

#print axioms oddSlope
#print axioms signedCenter

end SixSpineDegreeNineThreeLeafEndpoint
