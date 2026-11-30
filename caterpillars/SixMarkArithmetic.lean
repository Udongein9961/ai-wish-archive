import Lean

set_option warningAsError true

namespace SixMarkArithmetic

/-- The arguments are the powers corresponding to the five consecutive gaps.
Each monomial is the product of the factors outside one nonempty gap interval. -/
def energy (a b c d e : Int) : Int :=
  b*c*d*e + c*d*e + d*e + e + 1 +
  a*c*d*e + a*d*e + a*e + a +
  a*b*d*e + a*b*e + a*b + a*b*c*e + a*b*c + a*b*c*d

theorem fixedLastGap (a b b' c d d' e : Int) (h : b*d = b'*d') :
    energy a b c d e - energy a b' c d' e =
    (1+c)*(a*(b-b')*(1+e) + e*(d-d')*(1+a)) := by
  unfold energy
  grind

theorem fixedSecondGap (a b c c' d e e' : Int) (h : c*e = c'*e') :
    energy a b c d e - energy a b c' d e' =
    (1+d)*((1+a+a*b)*(e-e') + a*b*(c-c')) := by
  unfold energy
  grind

def cross (a b c d u v : Int) : Int :=
  c*d*v + d + a*c*d*v + a*d + a + a*b*d*u + a*b*u + u + a*b*c*u*v + c*u*v -
    (d*u*v + v + a*c*d*u*v + a*d*u*v + a*v + a*b*d*u*v + a*b*v + a*b*c*v + c + c*d*u)

theorem crossExpansion (a b c d u v : Int) :
    energy a (b*u) (c*v) d (a*b) - energy a b c (d*u) (a*b*v) =
    a*b*cross a b c d u v := by
  unfold energy cross
  grind

theorem carry_at_negative_three (coefficient quotient : Int) (n : Nat) :
    coefficient * (-3 : Int)^n =
    (coefficient-3*quotient)*(-3 : Int)^n - quotient*(-3 : Int)^(n+1) := by
  rw [Int.pow_succ]
  grind

theorem unique_lowest_mod_three (coefficient rest : Int) (h : coefficient % 3 ≠ 0) :
    coefficient - 3*rest ≠ 0 := by
  omega

#print axioms fixedLastGap
#print axioms fixedSecondGap
#print axioms crossExpansion
#print axioms carry_at_negative_three
#print axioms unique_lowest_mod_three

end SixMarkArithmetic
