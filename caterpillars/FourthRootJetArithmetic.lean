import Lean

set_option warningAsError true

namespace FourthRootJetArithmetic

theorem local_diagonal (a : Int) :
    16*(a-1)-4*a*(3*a-4)+a^2 = 32*a-11*a^2-16 := by
  grind

def geometric : Nat → Int
  | 0 => 0
  | n+1 => 1-3*geometric n

theorem geometric_unit (n : Nat) : geometric (n+1) % 3 = 1 := by
  change (1-3*geometric n) % 3 = 1
  omega

theorem pair_at_half (a b m : Nat) (ha : m ≤ a) (hb : m ≤ b)
    (h : (a+b)/2 ≤ m) : (a=m ∧ b=a+b-m) ∨ (b=m ∧ a=a+b-m) := by
  omega

theorem complete_product (a b u k n : Int) :
    (a+u)*(b+u)-k*(n+a+b+2) = (a+u-k)*(b+u-k) - k*n + 2*k*u-k^2-2*k := by
  grind

#print axioms local_diagonal
#print axioms geometric_unit
#print axioms pair_at_half
#print axioms complete_product

end FourthRootJetArithmetic
