import Lean

set_option warningAsError true

namespace FiveSpineThreeLeafRecognitionArithmetic

theorem eighth_options (B Bh h hh K : Int)
    (hL : 0 ≤ h ∧ h ≤ 2) (hH : 0 ≤ hh ∧ hh ≤ 2)
    (hl : h = 2 → B = 6) (hh' : hh = 2 → Bh = 6)
    (hZero : h = 0 → B ≥ 8)
    (hEqual : Bh + hh = B + h + K) (hMod : Bh % 6 = B % 6)
    (hK : K = 2 ∨ K = 4 ∨ K = 5 ∨ K = 8 ∨ K = 14) :
    (K = 4 ∧ h = 2 ∧ hh = 0 ∧ B = 6 ∧ Bh = 12) ∨
      (K = 5 ∧ hh = h - 1 ∧ Bh = B+6) := by
  by_cases hl2 : h = 2
  · have hB := hl hl2
    by_cases hH2 : hh = 2
    · have hBH := hh' hH2
      omega
    · omega
  · by_cases hL0 : h = 0
    · have hB := hZero hL0
      by_cases hH2 : hh = 2
      · have hBH := hh' hH2
        omega
      · omega
    · by_cases hH2 : hh = 2
      · have hBH := hh' hH2
        omega
      · omega

theorem center_two_excluded (T E correction : Int)
    (hT : T ≥ 21) (hE : E ≥ 0) (hC : correction ≤ 9) :
    2*T+31+4*E ≠ 51+correction := by omega

theorem three_twos_recognized (B Bh h hh K : Int)
    (hB : Bh ≤ B) (hL : 0 ≤ h) (hH : hh ≤ 2) (hK : K ≤ 8) :
    Bh+hh+K ≠ B+h+14 := by omega

abbrev Eisenstein := Int × Int

def mul (x y : Eisenstein) : Eisenstein :=
  (x.1*y.1-x.2*y.2,x.1*y.2+x.2*y.1-x.2*y.2)

def phases : List Eisenstein := [(1,0),(1,1),(0,1),(-1,0),(-1,-1),(0,-1)]

theorem endpoint_phase_excluded :
    phases.all (fun r => mul (1,-2) r != (1,3)) = true := by decide +kernel

#print axioms eighth_options
#print axioms center_two_excluded
#print axioms three_twos_recognized
#print axioms endpoint_phase_excluded

end FiveSpineThreeLeafRecognitionArithmetic
