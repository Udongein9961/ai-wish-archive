import Std

set_option warningAsError true

namespace SixSpineAlternatingSumsArithmetic

private theorem squareGap (x y : Int) (hx : 0 ≤ x) (hg : x+12 ≤ y) :
    144 ≤ y*y-x*x := by
  have h₁ := Int.mul_le_mul_of_nonneg_right (show 12 ≤ y-x by omega) (show 0 ≤ y+x by omega)
  have h₂ := Int.mul_le_mul_of_nonneg_left (show 12 ≤ y+x by omega) (show (0 : Int) ≤ 12 by omega)
  have heq : (y-x)*(y+x) = y*y-x*x := by grind
  omega

theorem sameSquare (x y : Int) (hx : 0 ≤ x) (hy : 0 ≤ y) (hr : x%12=y%12)
    (hxy : x*x-y*y ≤ 120) (hyx : y*y-x*x ≤ 120) : x=y := by
  by_cases h : x=y
  · exact h
  by_cases hlt : x < y
  · have hg : x+12 ≤ y := by omega
    have := squareGap x y hx hg
    omega
  · have hg : y+12 ≤ x := by omega
    have := squareGap y x hy hg
    omega

theorem evenFourCounts (k k' m m' : Int)
    (hk : k%2=0) (hk' : k'%2=0) (hr : m%3=m'%3)
    (hm : 0 ≤ m ∧ m ≤ 10) (hm' : 0 ≤ m' ∧ m' ≤ 10)
    (he : 2*k+m=2*k'+m') : k=k' ∧ m=m' := by
  omega

#print axioms sameSquare
#print axioms evenFourCounts

end SixSpineAlternatingSumsArithmetic
