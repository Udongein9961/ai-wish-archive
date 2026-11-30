import Std

set_option warningAsError true

namespace SixSpineEvenFourEndpointArithmetic

theorem boundaryCorrection (h count t : Int) (hl : -9 ≤ count) (hr : count ≤ 9)
    (he : (198*t+2896)*h=396*count) : h=0 := by
  have hfactor : (198*t+2896)*h=198*(t*h)+2896*h := by grind
  have multiple : h%99=0 := by omega
  by_cases h0 : 0 ≤ h
  · by_cases heq : h=0
    · exact heq
    have hh : 99 ≤ h := by omega
    by_cases hs : 0 ≤ 198*t+2896
    · have hc : 74 ≤ 198*t+2896 := by omega
      have h₁ := Int.mul_le_mul_of_nonneg_right hc h0
      have h₂ := Int.mul_le_mul_of_nonneg_left hh (show (0:Int) ≤ 74 by omega)
      omega
    · have hc : 198*t+2896 ≤ -74 := by omega
      have h₁ := Int.mul_le_mul_of_nonneg_right hc h0
      have h₂ := Int.mul_le_mul_of_nonpos_left (show (-74:Int) ≤ 0 by omega) hh
      omega
  · have hh : h ≤ -99 := by omega
    by_cases hs : 0 ≤ 198*t+2896
    · have hc : 74 ≤ 198*t+2896 := by omega
      have h₁ := Int.mul_le_mul_of_nonpos_right hc (show h ≤ 0 by omega)
      have h₂ := Int.mul_le_mul_of_nonneg_left hh (show (0:Int) ≤ 74 by omega)
      omega
    · have hc : 198*t+2896 ≤ -74 := by omega
      have h₁ := Int.mul_le_mul_of_nonpos_right hc (show h ≤ 0 by omega)
      have h₂ := Int.mul_le_mul_of_nonpos_left (show (-74:Int) ≤ 0 by omega) hh
      omega

#print axioms boundaryCorrection

end SixSpineEvenFourEndpointArithmetic
