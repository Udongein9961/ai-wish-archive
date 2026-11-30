import Std

set_option warningAsError true

namespace FiveSpineDegreeFourFamiliesArithmetic

def typeA (a c e : Int) : Int :=
  5 + 2*(if e = 1 then 1 else 0) + 2*(if a = 1 ∧ c = 0 then 1 else 0)
    + 2*(if e = 1 ∧ c = 0 then 1 else 0) + (if a+c+e = 3 then 1 else 0)

def typeB (b d : Int) : Int :=
  8 + 3*(if b = 0 then 1 else 0) + 3*(if d = 0 then 1 else 0)
    + (if b+d = 2 then 1 else 0)

theorem differentFifthCoefficient (a b c d e : Int)
    (hb : 0 ≤ b) (hd : 0 ≤ d) (hB : 2 ≤ b+d)
    (hT : a+c+e+1 = b+d+2) : typeA a c e ≠ typeB b d := by
  intro h
  unfold typeA typeB at h
  split at h <;> split at h <;> split at h <;> split at h <;>
  split at h <;> split at h <;> split at h <;> omega

theorem evenPairVariance (b d : Int) :
    81*(b^2+d^2)+18*b*d = 45*(b+d)^2+36*(b-d)^2 := by
  grind

#print axioms differentFifthCoefficient
#print axioms evenPairVariance

end FiveSpineDegreeFourFamiliesArithmetic
