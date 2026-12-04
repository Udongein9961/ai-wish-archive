import Lean

set_option warningAsError true

namespace HeavyMarkedSpineArithmetic

theorem order_decode (e t n : Nat) (hn : n < e) :
    (e*t+n)/e = t ∧ (e*t+n)%e = n := by
  have he : 0 < e := Nat.zero_lt_of_lt hn
  simp [Nat.mul_add_div he, Nat.div_eq_of_lt hn, Nat.mod_eq_of_lt hn]

theorem wronskian_budget (e n u r chooseU chooseR : Nat)
    (hu : 3 ≤ u) (hr : r ≤ u) (hc : chooseR ≤ chooseU)
    (he : 3*u*n + 5*chooseU + 3*(u-1) < 3*e) :
    3*n < e ∧ 3*r*n + 5*chooseR + 3*(r-1) < 3*e := by
  have first := Nat.mul_le_mul_right n (show 9 ≤ 3*u by omega)
  have second := Nat.mul_le_mul_right n (show 3*r ≤ 3*u by omega)
  omega

def f (c : Int) : Int := 2*c-3
def g (c : Int) : Int := (f c * f c-5)/4

theorem color_moments :
    f 0 + f 1 + f 2 + f 3 = 0 ∧
    f 0^2 + f 1^2 + f 2^2 + f 3^2 = 20 ∧
    g 0 + g 1 + g 2 + g 3 = 0 ∧
    g 0^2 + g 1^2 + g 2^2 + g 3^2 = 4 := by
  decide

theorem variance_with_three_leaves (value quadratic : Int)
    (h : value^2 = 5 + 4*quadratic) :
    3 * (3*(20-value^2) - value^2) = 120 - 48*quadratic := by
  omega

def negTernary : List Int → Int
  | [] => 0
  | digit :: rest => digit - 3 * negTernary rest

theorem mirror_digits_injective (a b : List Int) (hlen : a.length = b.length)
    (ha : ∀ x ∈ a, 0 ≤ x ∧ x ≤ 2) (hb : ∀ x ∈ b, 0 ≤ x ∧ x ≤ 2)
    (hv : negTernary a = negTernary b) : a = b := by
  induction a generalizing b with
  | nil => exact (List.length_eq_zero_iff.mp hlen.symm).symm
  | cons x xs ih =>
    cases b with
    | nil => simp at hlen
    | cons y ys =>
      have hx := ha x (by simp)
      have hy := hb y (by simp)
      simp only [negTernary] at hv
      have hxy : x = y := by omega
      have hrest : negTernary xs = negTernary ys := by omega
      have hxs : ∀ d ∈ xs, 0 ≤ d ∧ d ≤ 2 := fun d hd => ha d (by simp [hd])
      have hys : ∀ d ∈ ys, 0 ≤ d ∧ d ≤ 2 := fun d hd => hb d (by simp [hd])
      have htail := ih ys (by simpa using hlen) hxs hys hrest
      rw [hxy, htail]

theorem orientation_residue (tail : Int) : 4 + 3*tail ≠ 0 ∧ -4 + 3*tail ≠ 0 := by
  omega

#print axioms order_decode
#print axioms wronskian_budget
#print axioms color_moments
#print axioms variance_with_three_leaves
#print axioms mirror_digits_injective
#print axioms orientation_residue

end HeavyMarkedSpineArithmetic
