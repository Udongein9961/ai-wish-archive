import Lean

set_option warningAsError true

namespace FiveSpineDegreeSevenMultipleArithmetic

theorem endpoint_one_center (A B K c c' : Int)
    (h : 240*c*c+(-96*A-24*B+160-120*K)*c =
      240*c'*c'+(-96*A-24*B+160-120*K)*c') : c = c' := by
  by_cases hne : c = c'
  · exact hne
  have factor : (c-c')*(240*(c+c')-96*A-24*B+160-120*K) = 0 := by
    calc
      _ = (240*c*c+(-96*A-24*B+160-120*K)*c) -
          (240*c'*c'+(-96*A-24*B+160-120*K)*c') := by grind
      _ = 0 := by omega
  have impossible := (Int.mul_eq_zero.mp factor).resolve_left (show c-c' ≠ 0 by omega)
  omega

theorem identical_marked_end (A k c c' : Int) (hk : k = 2 ∨ k = 3)
    (h : 104*c*c-64*A*c+40*(c+2*k-A)*(c+2*k-A) =
      104*c'*c'-64*A*c'+40*(c'+2*k-A)*(c'+2*k-A)) : c = c' := by
  by_cases hne : c = c'
  · exact hne
  have factor : (c-c')*(144*(c+c'-A)+160*k) = 0 := by
    calc
      _ = (104*c*c-64*A*c+40*(c+2*k-A)*(c+2*k-A)) -
          (104*c'*c'-64*A*c'+40*(c'+2*k-A)*(c'+2*k-A)) := by grind
      _ = 0 := by omega
  have impossible := (Int.mul_eq_zero.mp factor).resolve_left (show c-c' ≠ 0 by omega)
  rcases hk with rfl | rfl <;> omega

private theorem positive_square (t : Int) : ∃ y : Int, 0 ≤ y ∧ y*y = t*t := by
  by_cases h : 0 ≤ t
  · exact ⟨t,h,rfl⟩
  · exact ⟨-t, by omega, by grind⟩

private theorem square_between (y m n : Int) (hy : 0 ≤ y) (hm : 0 ≤ m)
    (hlo : m*m < n) (hhi : n < (m+1)*(m+1)) (h : y*y = n) : False := by
  by_cases hle : y ≤ m
  · have bound := Int.mul_le_mul_of_nonneg_right hle hy
    have bound' := Int.mul_le_mul_of_nonneg_left hle hm
    omega
  · have hge : m+1 ≤ y := by omega
    have bound := Int.mul_le_mul_of_nonneg_right hge hy
    have bound' := Int.mul_le_mul_of_nonneg_left hge (show 0 ≤ m+1 by omega)
    omega

theorem mixed_two_sites (u v c e : Int)
    (hu : 3 ≤ u) (hv : 3 ≤ v) (hc : 3 ≤ c) (he : 3 ≤ e)
    (hsum : u+v = c+e)
    (hcoeff : 4-e+6*(if c=3 then 1 else 0)+5*(if e=3 then 1 else 0)-
      6*(if u=3 then 1 else 0)-6*(if v=3 then 1 else 0) = 0)
    (hvar : 5*(u-v)*(u-v) = 5*c*c-8*e*c+5*e*e-4*e) : False := by
  have choices : e=3 ∨ e=4 ∨ (e=10 ∧ c=3) := by
    split at hcoeff <;> split at hcoeff <;> split at hcoeff <;> split at hcoeff <;> omega
  rcases choices with rfl | rfl | ⟨rfl,rfl⟩
  · have marked : u=3 ∨ v=3 := by
      split at hcoeff <;> split at hcoeff <;> split at hcoeff <;> split at hcoeff <;> omega
    have hsquare : (u-v)*(u-v) = (c-3)*(c-3) := by
      rcases marked with rfl | rfl <;> grind
    have impossible : 12-6*c = 0 := by
      calc
        _ = 5*(c-3)*(c-3)-(5*c*c-8*3*c+5*3*3-4*3) := by grind
        _ = 0 := by grind
    omega
  · obtain ⟨y,hy,hysq⟩ := positive_square (u-v)
    have hscaled : 5*(y*y) = 5*(c*c)-32*c+64 := by grind
    have hmin : 7 ≤ c := by omega
    have ident : (5*y-(5*c-16))*(5*y+(5*c-16)) = 64 := by grind
    have right : 0 < 5*y+(5*c-16) := by omega
    have left : 0 < 5*y-(5*c-16) := by
      by_cases hn : 0 < 5*y-(5*c-16)
      · exact hn
      · have hh := Int.mul_le_mul_of_nonneg_right
          (show 5*y-(5*c-16) ≤ 0 by omega) (show 0 ≤ 5*y+(5*c-16) by omega)
        omega
    have upper := Int.mul_le_mul_of_nonneg_right
      (show 1 ≤ 5*y-(5*c-16) by omega) (show 0 ≤ 5*y+(5*c-16) by omega)
    have hc7 : c = 7 := by omega
    have square17 : y*y=17 := by rw [hc7] at hscaled; omega
    exact square_between y 4 17 hy (by decide) (by decide) (by decide) square17
  · obtain ⟨y,hy,hysq⟩ := positive_square (u-v)
    have square53 : y*y=53 := by grind
    exact square_between y 7 53 hy (by decide) (by decide) (by decide) square53

#print axioms endpoint_one_center
#print axioms identical_marked_end
#print axioms mixed_two_sites

end FiveSpineDegreeSevenMultipleArithmetic
