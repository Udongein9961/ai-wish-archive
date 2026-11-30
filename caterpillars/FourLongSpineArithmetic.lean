import Std

namespace FourLongSpineArithmetic

/-- The exact Bézout column operation has an integral inverse. -/
theorem bezoutColumnsInverse (a b u v x y : Int) (h : u*a+v*b=1) :
    a*(u*x-b*y)+b*(v*x+a*y)=x ∧
    -v*(u*x-b*y)+u*(v*x+a*y)=y ∧
    u*(a*x+b*y)-b*(-v*x+u*y)=x ∧
    v*(a*x+b*y)+a*(-v*x+u*y)=y := by
  grind

/-- Quadratic jet coefficients stay integral after fixing the parity chart. -/
theorem evenStepBinomial (e z : Int) :
    (e+12*z)*(e+12*z-1) = e*(e-1)+12*(2*e-1)*z+144*z*z := by
  grind

/-- Products respect the substitution of congruent residue representatives. -/
theorem productResidue (m x y a b u v : Int) (hx : x=a+m*u) (hy : y=b+m*v) :
    x*y-a*b=m*(u*b+a*v+m*u*v) := by
  grind

theorem tenSpineZeroPositions (a b c d : Int)
    (ha : 2≤a) (hb : a+2≤b) (hc : b+2≤c) (hd : c+2≤d) (he : d≤9)
    (h1 : b-a≠3) (h2 : c-b≠3) (h3 : d-c≠3) :
    (a=2 ∧ b=4 ∧ c=6 ∧ d=8) ∨ (a=3 ∧ b=5 ∧ c=7 ∧ d=9) := by
  omega

theorem elevenSpineZeroPositions (a b c d e : Int)
    (ha : 2≤a) (hb : a+2≤b) (hc : b+2≤c) (hd : c+2≤d)
    (he : d+2≤e) (hf : e≤10) : a=2 ∧ b=4 ∧ c=6 ∧ d=8 ∧ e=10 := by
  omega

#print axioms bezoutColumnsInverse
#print axioms evenStepBinomial
#print axioms productResidue
#print axioms tenSpineZeroPositions
#print axioms elevenSpineZeroPositions

end FourLongSpineArithmetic
