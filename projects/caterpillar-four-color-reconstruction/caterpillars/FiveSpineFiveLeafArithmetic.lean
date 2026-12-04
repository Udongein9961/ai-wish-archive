import Lean

set_option warningAsError true

namespace FiveSpineFiveLeafArithmetic

def twicePositive (x y : Int) : Int := 2*x^2+y^2-2*x*y
def variance (x y : Int) : Int := 40*x^2+36*y^2-24*x*y

theorem variance_change (x y x' y' : Int) :
    variance x' y' - variance x y =
      16*(x'^2-x^2)+24*(y'^2-y^2)+12*(twicePositive x' y'-twicePositive x y) := by
  simp only [variance, twicePositive]
  grind

theorem square_difference_mod_four (x x' : Int) (h : x%2 = x'%2) : (x'^2-x^2)%4 = 0 := by
  let k := x'/2-x/2
  have hk : x' = x+2*k := by simp only [k]; omega
  have hfactor : x'^2-x^2 = 4*(k*x+k^2) := by rw [hk]; grind
  omega

theorem discard_boundary_difference (x y x' y' extra : Int)
    (hx : x%2 = x'%2) (hy : y%2 = y'%2)
    (hV : variance x' y' = variance x y)
    (hQ : twicePositive x' y' - twicePositive x y + 2*extra = 0)
    (hlo : -3 ≤ extra) (hhi : extra ≤ 3) :
    extra = 0 ∧ twicePositive x' y' = twicePositive x y := by
  have hX := square_difference_mod_four x x' hx
  have hY := square_difference_mod_four y y' hy
  have h := variance_change x y x' y'
  rw [hV] at h
  omega

theorem crossing_congruence (A B c k ends isCenterFive v q : Int)
    (hv : v = 16*A-52*c+6*B-50)
    (hq : q = 2*B-6*c-2*k-4*ends+8*isCenterFive)
    (h : (v-q-4*B)%8 = 0) : (c+k+2*ends)%4 = 1 := by
  omega

theorem odd_coefficients (A B a : Int) : 9-2*a ≠ 0 ∧ 2*(B-A+a)-1 ≠ 0 := by
  omega

#print axioms variance_change
#print axioms square_difference_mod_four
#print axioms discard_boundary_difference
#print axioms crossing_congruence
#print axioms odd_coefficients

end FiveSpineFiveLeafArithmetic
