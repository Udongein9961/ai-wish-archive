import Lean

set_option warningAsError true

namespace SixSpineDegreeEightOddEndpointArithmetic

theorem primitive_shift (b c d : Int)
    (hb : b%2=0) (hc : c%2=0)
    (hK : 4*b-2*c+3*d=0) (hL : 10*b-3*c+7*d=0) :
    ∃ t : Int, t%2=0 ∧ b= -5*t ∧ c=2*t ∧ d=8*t := by
  refine ⟨c/2,?_,?_,?_,?_⟩ <;> omega

def E (A B K U V : Int) : Int := -56*A+32*B-20*K-4*U+70*V+208
def F (A B K U V : Int) : Int := -396*A-192*B-252*K+156*U+750*V+588

theorem eliminate_V (A B K U V : Int) (hF : F A B K U V=0) :
    464*U=-476*A+1248*B+88*K+3828-25*E A B K U V := by
  unfold E F at *
  omega

theorem even_shift_congruence (A B K U E' : Int)
    (hK : K%2=1)
    (he : 464*U=-476*A+1248*B+88*K+3828-25*E') :
    (9*E')%16=(4*A+12)%16 := by omega

theorem congruent_one (E' : Int) (hmod : (9*E')%16=0)
    (hsmall : -12 ≤ E' ∧ E' ≤ 12) : E'=0 := by omega

theorem congruent_three (E' : Int) (hmod : (9*E')%16=8)
    (hsmall : -12 ≤ E' ∧ E' ≤ 12) : E' = -8 ∨ E'=8 := by omega

theorem positive_shift_no_correction (t C : Int)
    (hpar : t%2=0) (hc : C=0 ∨ C=2 ∨ C=3 ∨ C=5)
    (hEq : (-8)*t= -4*C) (ht : t>0) : False := by omega

theorem negative_shift_no_correction (t C : Int)
    (hpar : t%2=0) (hc : C=0 ∨ C=6)
    (hEq : 8*t= -4*C) (ht : t<0) : False := by omega

#print axioms primitive_shift
#print axioms eliminate_V
#print axioms even_shift_congruence
#print axioms congruent_one
#print axioms congruent_three
#print axioms positive_shift_no_correction
#print axioms negative_shift_no_correction

end SixSpineDegreeEightOddEndpointArithmetic
