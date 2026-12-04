import Std

set_option warningAsError true

namespace SixSpineEvenBalancedSixBoundaryArithmetic

theorem sixLeafCount (m d slope : Int) (lo : 0 ≤ m) (hi : m ≤ 10)
    (modThree : m % 3 = 0) (dFour : d % 4 = 0)
    (eqn : d * slope = -10 * m) : m = 0 ∨ m = 6 := by
  have hm : d = 4 * (d / 4) := by omega
  have ht : d * slope = 4 * ((d / 4) * slope) := by
    rw [← Int.mul_assoc, ← hm]
  omega

theorem negDifferenceSize (t slope : Int) (ht : 0 < t) (ht4 : t % 4 = 0)
    (eqn : t * slope = 60) : t = 4 ∨ t = 12 ∨ t = 20 ∨ t = 60 := by
  have slopePos : 0 < slope := by
    by_cases hc : 0 < slope
    · exact hc
    · have hn : t * slope ≤ 0 := Int.mul_nonpos_of_nonneg_of_nonpos (by omega) (by omega)
      omega
  have bound : t ≤ 60 := by
    have hm := Int.mul_le_mul_of_nonneg_left (show 1 ≤ slope by omega) (show 0 ≤ t by omega)
    simpa [eqn] using hm
  have hs : t = 4 ∨ t = 8 ∨ t = 12 ∨ t = 16 ∨ t = 20 ∨ t = 24 ∨ t = 28 ∨
      t = 32 ∨ t = 36 ∨ t = 40 ∨ t = 44 ∨ t = 48 ∨ t = 52 ∨ t = 56 ∨ t = 60 := by omega
  rcases hs with h | h | h | h | h | h | h | h | h | h | h | h | h | h | h <;> rw [h] at eqn <;> omega

theorem squareAmongCandidates (z t : Int)
    (eqn : z * z = 4 * t) (hz : z % 4 = 0)
    (ht : t = 4 ∨ t = 12 ∨ t = 20 ∨ t = 60) : t = 4 := by
  let n := z / 4
  have hz' : z = 4 * n := by dsimp [n]; omega
  have hn : t = 4 * (n * n) := by
    have hh : (4 * n) * (4 * n) = 16 * (n * n) := by grind
    rw [hz', hh] at eqn
    omega
  have bound : n * n ≤ 15 := by omega
  have hn0 : -3 ≤ n ∧ n ≤ 3 := by
    constructor
    · by_cases hc : -3 ≤ n
      · exact hc
      · have h1 := Int.mul_le_mul_of_nonneg_right (show 4 ≤ -n by omega) (show 0 ≤ -n by omega)
        have hh : (-n) * (-n) = n * n := by grind
        omega
    · by_cases hc : n ≤ 3
      · exact hc
      · have h1 := Int.mul_le_mul_of_nonneg_right (show 4 ≤ n by omega) (show 0 ≤ n by omega)
        omega
  have cases : n = -3 ∨ n = -2 ∨ n = -1 ∨ n = 0 ∨ n = 1 ∨ n = 2 ∨ n = 3 := by omega
  rcases cases with h | h | h | h | h | h | h <;> rw [h] at hn <;> omega

theorem shrinkingCenter (h z zl limit : Int) (ht : 0 < h)
    (hz : -limit ≤ z ∧ z ≤ limit) (hl : limit < zl) (he : z * z = zl * zl + 4 * h) : False := by
  have ha : 0 ≤ zl + z := by omega
  have hb : 0 ≤ zl - z := by omega
  have hprod := Int.mul_nonneg ha hb
  have hs : (zl + z) * (zl - z) = zl * zl - z * z := by grind
  omega

theorem sevenProfile (ends near center : Int)
    (he : 0 ≤ ends ∧ ends ≤ 2) (hn : 0 ≤ near ∧ near ≤ 2) (hc : 0 ≤ center ∧ center ≤ 2)
    (sum : ends + 2 * near + 2 * center = 7) :
    ends = 1 ∧ (near = 1 ∧ center = 2 ∨ near = 2 ∧ center = 1) := by omega

theorem largeProfile (ends near center : Int)
    (he : 0 ≤ ends ∧ ends ≤ 2) (hn : 0 ≤ near ∧ near ≤ 2) (hc : 0 ≤ center ∧ center ≤ 2)
    (sum : 8 ≤ ends + 2 * near + 2 * center)
    (noFirst : ends = 2 → near = 2 → center ≠ 1)
    (noSecond : ends = 2 → center = 2 → near ≠ 1) : near = 2 ∧ center = 2 := by omega

#print axioms sixLeafCount
#print axioms negDifferenceSize
#print axioms squareAmongCandidates
#print axioms shrinkingCenter
#print axioms sevenProfile
#print axioms largeProfile

end SixSpineEvenBalancedSixBoundaryArithmetic
