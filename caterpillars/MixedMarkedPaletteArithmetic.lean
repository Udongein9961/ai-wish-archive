import Std

namespace MixedMarkedPaletteArithmetic

def placementWeight (d before : Int) : Int := d * (6 * (d + 2 * before) - 19)

theorem placementWeightResidue (d before : Int) :
    placementWeight d before % 3 = (-19*d) % 3 := by
  have h : placementWeight d before = 3*(2*d*(d+2*before))-19*d := by
    unfold placementWeight
    grind
  rw [h]
  omega

theorem distinguishLabels (a b beforeA beforeB : Int)
    (ha : 0 ≤ a ∧ a ≤ 2) (hb : 0 ≤ b ∧ b ≤ 2)
    (h : placementWeight a beforeA % 3 = placementWeight b beforeB % 3) : a = b := by
  rw [placementWeightResidue, placementWeightResidue] at h
  omega

theorem distinguishSignedLabels (a b beforeA beforeB : Int)
    (ha : -1 ≤ a ∧ a ≤ 1) (hb : -1 ≤ b ∧ b ≤ 1)
    (h : placementWeight a beforeA % 3 = placementWeight b beforeB % 3) : a = b := by
  rw [placementWeightResidue, placementWeightResidue] at h
  omega

theorem balancedCarry (sign : Int) (n : Nat) :
    2*sign*(-3)^n = -sign*(-3)^n - sign*(-3)^(n+1) := by
  rw [Int.pow_succ]
  grind

theorem bekirGolombConstantLabels (x0 x1 x2 x3 x4 x5 y0 y1 y2 y3 y4 y5 : Int)
    (h01 : x0 + x1 = y0 + y1) (h05 : x0 + x5 = y0 + y5)
    (h15 : x1 + x5 = y1 + y5) (h02 : x0 + x2 = y3 + y5)
    (h25 : x2 + x5 = y0 + y3) (h23 : x2 + x3 = y4 + y5)
    (h03 : x0 + x3 = y1 + y4) (h04 : x0 + x4 = y1 + y3)
    (h14 : x1 + x4 = y0 + y4) (h34 : x3 + x4 = y3 + y4)
    (h12 : x1 + x2 = y2 + y4) :
    x1=x0 ∧ x2=x0 ∧ x3=x0 ∧ x4=x0 ∧ x5=x0 ∧
    y0=x0 ∧ y1=x0 ∧ y2=x0 ∧ y3=x0 ∧ y4=x0 ∧ y5=x0 := by
  omega

#print axioms placementWeightResidue
#print axioms distinguishLabels
#print axioms distinguishSignedLabels
#print axioms balancedCarry
#print axioms bekirGolombConstantLabels

end MixedMarkedPaletteArithmetic
