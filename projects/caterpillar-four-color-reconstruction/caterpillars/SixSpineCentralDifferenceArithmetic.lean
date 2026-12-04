import Lean

set_option warningAsError true

namespace SixSpineCentralDifferenceArithmetic

theorem same_axis (p u z : Int) (hq : 3*p = 4*u) (hv : 164*p = 168*u+72*z) :
    19*u = 27*z ∧ 19*p = 36*z := by
  omega

theorem opposite_axis (r p z w : Int) (hw : w ≠ 0)
    (hq : (3*r-4*z)*p = 4*w*(r-2*z))
    (hv : (164*r-96*z)*p = 168*w*r-288*w*z) :
    (19*r-10*z)*(19*r-10*z) = 1012*(z*z) := by
  have identity : (164*r-96*z)*(4*w*(r-2*z))-(3*r-4*z)*(168*w*r-288*w*z) =
      w*(8*(19*r*r-20*z*r-48*z*z)) := by grind
  rw [← hq, ← hv] at identity
  have hzero : w*(8*(19*r*r-20*z*r-48*z*z)) = 0 := by
    rw [← identity]
    grind
  have hsecond := (Int.mul_eq_zero.mp hzero).resolve_left hw
  have hquad : 19*r*r-20*z*r-48*z*z = 0 := by omega
  calc
    _ = 1012*(z*z)+19*(19*r*r-20*z*r-48*z*z) := by grind
    _ = _ := by rw [hquad]; simp

theorem square_mod_eleven (n : Nat) (h : (n*n)%11 = 0) : n%11 = 0 := by
  rw [Nat.mul_mod] at h
  obtain hh | hh | hh | hh | hh | hh | hh | hh | hh | hh | hh :
      n%11 = 0 ∨ n%11 = 1 ∨ n%11 = 2 ∨ n%11 = 3 ∨ n%11 = 4 ∨ n%11 = 5 ∨
      n%11 = 6 ∨ n%11 = 7 ∨ n%11 = 8 ∨ n%11 = 9 ∨ n%11 = 10 := by omega
  all_goals simp_all

theorem square_1012_nat (y x : Nat) (h : x*x = 1012*(y*y)) : y = 0 := by
  induction y using Nat.strongRecOn generalizing x with
  | ind y ih =>
      by_cases hy : y = 0
      · exact hy
      · have hxMod : x%11 = 0 := square_mod_eleven x (by omega)
        let a := x/11
        have hx : x = 11*a := by dsimp [a]; omega
        have hxSquared : x*x = 121*(a*a) := by
          calc
            _ = (11*a)*(11*a) := congrArg (fun n : Nat => n*n) hx
            _ = _ := by grind
        have hyMod : y%11 = 0 := square_mod_eleven y (by omega)
        let b := y/11
        have hb : y = 11*b := by dsimp [b]; omega
        have hySquared : y*y = 121*(b*b) := by
          calc
            _ = (11*b)*(11*b) := congrArg (fun n : Nat => n*n) hb
            _ = _ := by grind
        have shrink : a*a = 1012*(b*b) := by omega
        have smaller : b < y := by dsimp [b]; omega
        have hbZero := ih b smaller a shrink
        omega

theorem square_1012_int (x y : Int) (h : x*x = 1012*(y*y)) : y = 0 := by
  have hn := congrArg Int.natAbs h
  simp only [Int.natAbs_mul] at hn
  have hnum : (1012 : Int).natAbs = 1012 := by decide
  rw [hnum] at hn
  exact Int.natAbs_eq_zero.mp (square_1012_nat y.natAbs x.natAbs hn)

theorem opposite_excluded (r p z w : Int) (hw : w ≠ 0) (hz : z ≠ 0)
    (hq : (3*r-4*z)*p = 4*w*(r-2*z))
    (hv : (164*r-96*z)*p = 168*w*r-288*w*z) : False := by
  exact hz (square_1012_int _ _ (opposite_axis r p z w hw hq hv))

theorem endpoint_sums (s1 s2 : Int) (h1 : 0 < s1) (h : -75*s1+56*s2-179 = 0) :
    ∃ j : Int, 0 ≤ j ∧ s1 = 23+56*j ∧ s2 = 34+75*j := by
  refine ⟨(s1-23)/56, ?_⟩
  omega

theorem final_positive (j k x x' : Int) (hj : 0 ≤ j)
    (hbound : -(23+56*j)^2 ≤ x*x') :
    0 < 118104*j*j+125856*j+30619+7452*k*k+19*x*x' := by
  have lower : 58520*(j*j)+76912*j+20568+7452*(k*k) ≤
      118104*j*j+125856*j+30619+7452*k*k+19*x*x' := by
    have identity : (118104*j*j+125856*j+30619+7452*k*k+19*x*x') -
        (58520*(j*j)+76912*j+20568+7452*(k*k)) = 19*(x*x'+(23+56*j)^2) := by grind
    omega
  have hjs := Int.mul_nonneg hj hj
  have hks : 0 ≤ k*k := by
    by_cases hk : 0 ≤ k
    · exact Int.mul_nonneg hk hk
    · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
  omega

theorem delay_ordered (u v a b : Int) (hu : 1 ≤ u) (huv : u < v)
    (hpar : u%2 = v%2) (ha : 0 ≤ a) (hb : b ≤ 3 ∧ b < v)
    (he : v*v+2*v-4*b = u*u+2*u-4*a) : False := by
  have factor : (v-u)*(u+v+2) = 4*(b-a) := by
    have h : (v-u)*(u+v+2) = (v*v+2*v)-(u*u+2*u) := by grind
    omega
  have hbig := Int.mul_le_mul_of_nonneg_right (show 2 ≤ v-u by omega)
    (show 0 ≤ u+v+2 by omega)
  rw [factor] at hbig
  have small : u = 1 ∧ v = 3 := by omega
  obtain ⟨rfl, rfl⟩ := small
  omega

theorem delay_injective (u v a b : Int)
    (hu : 1 ≤ u) (hv : 1 ≤ v) (hpar : u%2 = v%2)
    (ha : 0 ≤ a ∧ a ≤ 3 ∧ a < u) (hb : 0 ≤ b ∧ b ≤ 3 ∧ b < v)
    (he : v*v+2*v-4*b = u*u+2*u-4*a) : u = v := by
  rcases Int.lt_trichotomy u v with h | h | h
  · exact False.elim (delay_ordered u v a b hu h hpar ha.1 hb.2 he)
  · exact h
  · exact False.elim (delay_ordered v u b a hv h hpar.symm hb.1 ha.2 he.symm)

#print axioms same_axis
#print axioms opposite_axis
#print axioms square_1012_int
#print axioms opposite_excluded
#print axioms endpoint_sums
#print axioms final_positive
#print axioms delay_injective

end SixSpineCentralDifferenceArithmetic
