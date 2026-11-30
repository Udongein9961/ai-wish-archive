import Lean

set_option warningAsError true

namespace OneGapArithmetic

def distancesSquared (a b c h : Int) : Int :=
  b^2 + (h-b)^2 + (b-a)^2 + (c-b)^2

def distancesCubed (a b c h : Int) : Int :=
  b^3 + (h-b)^3 + (b-a)^3 + (c-b)^3

theorem five_point_center (a b b' c h : Int) (ha : 0 < a) (hc : c < h)
    (hb : b ≠ b') (hs : distancesSquared a b c h = distancesSquared a b' c h)
    (ht : distancesCubed a b c h = distancesCubed a b' c h) :
    a = h-c ∧ b' = h-b := by
  have sqFactor : 2*(b-b')*(2*(b+b')-(h+a+c)) = 0 := by
    unfold distancesSquared at hs
    grind
  have squareCenter : 2*(b+b') = h+a+c := by
    rcases Int.mul_eq_zero.mp sqFactor with h | h
    · omega
    · omega
  have cubeFactor : 3*(b-b')*((h+c-a)*(b+b')-(h^2+c^2-a^2)) = 0 := by
    unfold distancesCubed at ht
    grind
  have cubeCenter : (h+c-a)*(b+b') = h^2+c^2-a^2 := by
    rcases Int.mul_eq_zero.mp cubeFactor with h | h
    · omega
    · omega
  have hCancel : (h-c-a)*(h-c+a) = 0 := by grind
  rcases Int.mul_eq_zero.mp hCancel with hz | hz <;> omega

theorem long_end_gap (t m s : Int) (ht : 4 ≤ t) (hms : m < s) :
    s < (t-2)*s - (t-3)*m := by
  have h₁ : 0 < t-3 := by omega
  have h₂ : 0 < s-m := by omega
  have hprod := Int.mul_pos h₁ h₂
  grind

theorem rival_third_distance (s m g : Int) (hg : s < g) :
    min (2*m) g = s ↔ s = 2*m := by
  by_cases hle : 2*m ≤ g
  · rw [Int.min_eq_left hle]
    omega
  · rw [Int.min_eq_right (by omega)]
    omega

#print axioms five_point_center
#print axioms long_end_gap
#print axioms rival_third_distance

end OneGapArithmetic
