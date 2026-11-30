import Lean

set_option warningAsError true

namespace CyclotomicArithmetic

def phi (q : Int) : Int := 1 + q + q^2

/-- Numerator of the derivative of `(1+q²+q³)/(1+q+q³)`. -/
theorem derivative_factor (q : Int) :
    (2*q+3*q^2)*(1+q+q^3) - (1+q^2+q^3)*(1+3*q^2) =
      phi q * (-q^2+3*q-1) := by
  unfold phi
  grind

theorem quotient_phase (q : Int) :
    (1+q^2+q^3) + q*(1+q+q^3) = phi q*(1+q^2) := by
  unfold phi
  grind

/-- The coefficient used to distinguish the two possible minimum exponents. -/
theorem leading_sign (q : Int) :
    (1-q^2)*q^2 + (1+2*q) = phi q * (-q^2+q+1) := by
  unfold phi
  grind

theorem square_sum_decodes (a b c d : Int) (hSum : a+b = c+d)
    (hSquares : a*a+b*b = c*c+d*d) : (a = c ∧ b = d) ∨ (a = d ∧ b = c) := by
  have hSquaredSum := congrArg (fun x : Int => x*x) hSum
  have hProd : a*b = c*d := by grind
  have hMulSum := congrArg (fun x : Int => a*x) hSum
  have hFactor : (a-c)*(a-d) = 0 := by grind
  rcases Int.mul_eq_zero.mp hFactor with h | h
  · exact Or.inl ⟨by omega, by omega⟩
  · exact Or.inr ⟨by omega, by omega⟩

theorem shifted_odd_order (k e f : Nat) (he : e % 6 = k) (hf : f % 6 = k)
    (p q : Nat) (hp : p = 0 ∨ p = 2) (hq : q = 0 ∨ q = 2)
    (h : e+p = f+q) : e = f ∧ p = q := by
  rcases hp with hp | hp <;> rcases hq with hq | hq <;> omega

theorem even_phase_gap (a b c d : Int)
    (hab : b ≤ a) (hcd : d ≤ c) (hSum : a+b = c+d)
    (hResidue : a % 6 = c % 6) (hDistinct : a < c) :
    144 ≤ (c-d)*(c-d) - (a-b)*(a-b) := by
  have hGap : 12 ≤ (c-d)-(a-b) := by omega
  have hOther : 12 ≤ (c-d)+(a-b) := by omega
  have hProd : 144 ≤ ((c-d)-(a-b))*((c-d)+(a-b)) := by
    calc
      144 = 12*12 := by decide
      _ ≤ ((c-d)-(a-b))*12 := Int.mul_le_mul_of_nonneg_right hGap (by decide)
      _ ≤ ((c-d)-(a-b))*((c-d)+(a-b)) :=
        Int.mul_le_mul_of_nonneg_left hOther (by omega)
  have hExpand : ((c-d)-(a-b))*((c-d)+(a-b)) = (c-d)*(c-d) - (a-b)*(a-b) := by
    grind
  rwa [hExpand] at hProd

#print axioms derivative_factor
#print axioms quotient_phase
#print axioms leading_sign
#print axioms square_sum_decodes
#print axioms shifted_odd_order
#print axioms even_phase_gap

end CyclotomicArithmetic
