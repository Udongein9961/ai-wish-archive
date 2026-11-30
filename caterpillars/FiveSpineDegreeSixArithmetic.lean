import Lean

set_option warningAsError true

namespace FiveSpineDegreeSixArithmetic

private def twice (P U : Int) : Int := 48*(P^2+U-2*P)
private def third (P U : Int) : Int := 8*(P^3+3*P*U-6*P^2-6*U+8*P)
private def fourth (P U : Int) : Int :=
  P^4+6*P^2*U+U^2-12*P^3-36*P*U+44*P^2+44*U-48*P
private def f2 (P U : Int) : Int := twice P U+384
private def f3 (P U : Int) : Int := third P U-twice P U+192*P
private def f4 (P U : Int) : Int :=
  fourth P U-2*third P U-twice P U+192*P^2-768*P

theorem normalized_fourth_product (P Q U W : Int) :
    let T := P+Q
    let C := U+W
    192*(2*(f4 P U+f4 Q W)+(P+2)*f3 Q W+(Q+2)*f3 P U) +
      f2 P U*f2 Q W =
    192*(768-1184*T+472*T^2-40*T^3+2*T^4-192*P*Q+
      (88-120*T+12*T^2)*C+2*C^2+8*U*W) := by
  simp only [f2, f3, f4, twice, third, fourth]
  grind

private def symVariance (A B : Int) : Int :=
  41*(A-6)^2+45*(B-6)^2-30*(A-6)*(B-6)-54*(A-6)+162*(B-6)+729

theorem complementary_variance_difference (A B : Int) :
    symVariance (B+1) (A-1)-symVariance A B = 4*(A-B-1)*(A+B+13) := by
  unfold symVariance
  grind

theorem antisymmetric_variance_in_pair_coordinates (s v : Int) :
    40*(s+v)^2+36*(s-v)^2-24*(s+v)*(s-v)=4*(13*s^2+25*v^2+2*s*v) := by
  grind

theorem complementary_tenth_cancellation (T k : Int) :
    k*(3*(T-1)^2+k^2+20-k^2-23+6*T-3*T^2)=0 := by
  grind

theorem complementary_even_swap_impossible (a d e : Int) :
    2*a ≠ d+e+1-(e-d) := by
  omega

theorem positive_or_reversed (s v : Int) (h : s*v=0) : s=0 ∨ v=0 := by
  exact Int.mul_eq_zero.mp h

theorem factor_middle_six (b b' T : Int) (h : b'*(b'+1-T)=b*(b+1-T)) :
    b'=b ∨ b'+b+1=T := by
  have h1 : (b'-b)*(b'+b+1-T)=b'*(b'+1-T)-b*(b+1-T) := by grind
  have h0 : (b'-b)*(b'+b+1-T)=0 := by omega
  rcases Int.mul_eq_zero.mp h0 with h2 | h2
  · left
    omega
  · right
    omega

theorem first_order_lift_product (p k a b r s : Int) :
    (1+p*k*a+p^2*k*r)*(1+p*k*b+p^2*k*s)-1-p*k*(a+b) =
      p^2*k*(r+s+k*(a+p*r)*(b+p*s)) := by
  grind

#print axioms normalized_fourth_product
#print axioms complementary_variance_difference
#print axioms antisymmetric_variance_in_pair_coordinates
#print axioms complementary_tenth_cancellation
#print axioms complementary_even_swap_impossible
#print axioms positive_or_reversed
#print axioms factor_middle_six
#print axioms first_order_lift_product

end FiveSpineDegreeSixArithmetic
