import Lean

set_option warningAsError true

namespace FiveSpineDegreeFourWithinArithmetic

def reducedVariance (A c x : Int) : Int :=
  104*(c-3)*(c-3)-(64*(A-9)-120)*(c-3)+40*x*x+36+24*x

theorem central_shift (a e k : Int) :
    reducedVariance (a+3+e+k) (3+k) (a-e) -
      reducedVariance (a+3+e+k) 3 (a-e-k) = 16*k*(a-9*e+33) := by
  unfold reducedVariance
  grind

theorem independent_mod_three (a e k : Int) (ha : a % 3 = 1) (hk : k ≠ 0) :
    16*k*(a-9*e+33) ≠ 0 := by
  intro h
  have he := (Int.mul_eq_zero.mp h).resolve_left (by omega : 16*k ≠ 0)
  omega

theorem directional_difference (a b c d e f x y u v t : Int) :
    (a*(x+t*u)*(x+t*u)+b*(x+t*u)*(y+t*v)+c*(y+t*v)*(y+t*v)+
      d*(x+t*u)+e*(y+t*v)+f)-(a*x*x+b*x*y+c*y*y+d*x+e*y+f) =
        t*(a*u*(2*x+t*u)+b*(u*y+v*x+t*u*v)+c*v*(2*y+t*v)+d*u+e*v) := by
  grind

#print axioms central_shift
#print axioms independent_mod_three
#print axioms directional_difference

end FiveSpineDegreeFourWithinArithmetic
