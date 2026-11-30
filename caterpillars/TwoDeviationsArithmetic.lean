import Lean

set_option warningAsError true

namespace TwoDeviationsArithmetic

def fourthLeft (d e p : Int) : Int :=
  d * (6*d - 19) + e * (12*d + 6*e - 19) * p

def fourthRight (d e p : Int) : Int := fourthLeft e d p

def oddSecondLeft (d e s p : Int) : Int :=
  4 + 3*e + p * (8*s - 4 + 5*d + 2*e)

def oddSecondRight (d e s p : Int) : Int := oddSecondLeft e d s p

def determinantConstant (d e : Int) : Int :=
  18 * (d^2 + d*e + e^2) - 33 * (d + e) - 76

def determinantLinear (d e s : Int) : Int :=
  30 * (d^2 + e^2) + 78*d*e + (48*s - 119) * (d + e) - 152*s + 76

theorem reflected_coefficient (d e p : Int) :
    fourthLeft d e p - fourthRight d e p =
      (d-e) * (6*(d+e) - 19) * (1-p) := by
  unfold fourthRight fourthLeft
  grind

theorem even_determinant (d e p : Int) :
    fourthLeft d e p * (e+d*p) - fourthRight d e p * (d+e*p) =
      6*d*e*(d-e)*(1-p)^2 := by
  unfold fourthRight fourthLeft
  grind

theorem mixed_coefficient (d e p : Int) :
    p * fourthLeft d e p - fourthRight d e p =
      e*(p-1) * (12*d*p + (6*e-19)*(p+1)) := by
  unfold fourthRight fourthLeft
  grind

theorem mixed_residue (d e m : Int) :
    (12*d + (6*e-19)*(1 + 3*m)) % 3 = 2 := by
  have h : 12*d + (6*e-19)*(1 + 3*m) =
      3*(4*d + 2*e - 6 + (6*e-19)*m) - 1 := by grind
  rw [h, Int.sub_emod, Int.mul_emod]
  simp

theorem odd_determinant (d e s p : Int) :
    fourthLeft d e p * oddSecondRight d e s p -
      fourthRight d e p * oddSecondLeft d e s p =
      (d-e)*(1-p)*(determinantConstant d e + p*determinantLinear d e s) := by
  unfold fourthRight fourthLeft oddSecondRight oddSecondLeft
    determinantConstant determinantLinear
  grind

#print axioms reflected_coefficient
#print axioms even_determinant
#print axioms mixed_coefficient
#print axioms mixed_residue
#print axioms odd_determinant

end TwoDeviationsArithmetic
