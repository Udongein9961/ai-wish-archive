import Lean

set_option warningAsError true

namespace FiveSpineSingleThreeArithmetic

theorem square_mod_five (n : Nat) (h : (n*n)%5 = 0) : n%5 = 0 := by
  rw [Nat.mul_mod] at h
  obtain h0 | h1 | h2 | h3 | h4 : n%5 = 0 ∨ n%5 = 1 ∨ n%5 = 2 ∨ n%5 = 3 ∨ n%5 = 4 := by omega
  · exact h0
  · simp [h1] at h
  · simp [h2] at h
  · simp [h3] at h
  · simp [h4] at h

theorem square_145_nat (y x : Nat) (h : x*x = 145*(y*y)) : x = 0 ∧ y = 0 := by
  induction y using Nat.strongRecOn generalizing x with
  | ind y ih =>
    by_cases hy : y = 0
    · subst y
      simp at h
      exact ⟨(Nat.mul_eq_zero.mp h).elim id id, rfl⟩
    · have hx5 : x%5 = 0 := square_mod_five x (by omega)
      let X := x/5
      have hx : x = 5*X := by dsimp [X]; omega
      have hx' : x*x = 25*(X*X) := by rw [hx]; grind
      have hy5 : y%5 = 0 := square_mod_five y (by omega)
      let Y := y/5
      have hy' : y = 5*Y := by dsimp [Y]; omega
      have hy'' : y*y = 25*(Y*Y) := by rw [hy']; grind
      have hSmall : Y < y := by dsimp [Y]; omega
      have hReduced : X*X = 145*(Y*Y) := by omega
      have hzero := ih Y hSmall X hReduced
      omega

theorem square_145_int (x y : Int) (h : x*x = 145*(y*y)) : x = 0 ∧ y = 0 := by
  have hn := congrArg Int.natAbs h
  simp only [Int.natAbs_mul] at hn
  have hnum : (145 : Int).natAbs = 145 := by decide
  rw [hnum] at hn
  have hz := square_145_nat y.natAbs x.natAbs hn
  exact ⟨Int.natAbs_eq_zero.mp hz.1, Int.natAbs_eq_zero.mp hz.2⟩

theorem bilinear_degeneracy (p r q s : Int)
    (hV : (10*p-3*r)*q+(9*r-3*p)*s = 0)
    (hQ : (5*p-3*r)*q+(3*r-3*p)*s = 0) :
    (p = 0 ∧ r = 0) ∨ (q = 0 ∧ s = 0) := by
  by_cases hs : s = 0
  · by_cases hq : q = 0
    · exact Or.inr ⟨hq,hs⟩
    · simp [hs] at hV hQ
      have hv := (Int.mul_eq_zero.mp hV).resolve_right hq
      have hq' := (Int.mul_eq_zero.mp hQ).resolve_right hq
      exact Or.inl ⟨by omega, by omega⟩
  · have hdet : -3*(5*p*p+5*p*r-6*r*r)*s =
        (10*p-3*r)*((5*p-3*r)*q+(3*r-3*p)*s) - (5*p-3*r)*((10*p-3*r)*q+(9*r-3*p)*s) := by
      grind
    rw [hV,hQ] at hdet
    have hz : -3*(5*p*p+5*p*r-6*r*r) = 0 := (Int.mul_eq_zero.mp (by simpa using hdet)).resolve_right hs
    have hquad : 5*p*p+5*p*r-6*r*r = 0 := by omega
    have hsquare : (10*p+5*r)*(10*p+5*r) = 145*(r*r) := by
      calc
        _ = 145*(r*r)+20*(5*p*p+5*p*r-6*r*r) := by grind
        _ = 145*(r*r) := by rw [hquad]; simp
    obtain ⟨a,b⟩ := square_145_int _ _ hsquare
    exact Or.inl ⟨by omega,b⟩

theorem center_forms (x y x' y' : Int)
    (hV : 10*x'*x'+9*y'*y'-6*x'*y' = 10*x*x+9*y*y-6*x*y)
    (hQ : 5*x'*x'+3*y'*y'-6*x'*y' = 5*x*x+3*y*y-6*x*y) :
    (x' = x ∧ y' = y) ∨ (x' = -x ∧ y' = -y) := by
  have hv : (10*(x'-x)-3*(y'-y))*(x'+x)+(9*(y'-y)-3*(x'-x))*(y'+y) = 0 := by
    calc
      _ = (10*x'*x'+9*y'*y'-6*x'*y')-(10*x*x+9*y*y-6*x*y) := by grind
      _ = 0 := by omega
  have hq : (5*(x'-x)-3*(y'-y))*(x'+x)+(3*(y'-y)-3*(x'-x))*(y'+y) = 0 := by
    calc
      _ = (5*x'*x'+3*y'*y'-6*x'*y')-(5*x*x+3*y*y-6*x*y) := by grind
      _ = 0 := by omega
  rcases bilinear_degeneracy (x'-x) (y'-y) (x'+x) (y'+y) hv hq with h | h
  · exact Or.inl ⟨by omega,by omega⟩
  · exact Or.inr ⟨by omega,by omega⟩

theorem endpoint_slopes (x y y' : Int)
    (hv : 3*y'*y'-2*x*y' = 3*y*y-2*x*y)
    (hq : y'*y'-2*x*y'-2*y' = y*y-2*x*y-2*y) : y' = y := by
  by_cases he : y'-y = 0
  · omega
  · have a : (y'-y)*(3*(y'+y)-2*x) = 0 := by
      calc
        _ = (3*y'*y'-2*x*y')-(3*y*y-2*x*y) := by grind
        _ = 0 := by omega
    have b : (y'-y)*(y'+y-2*x-2) = 0 := by
      calc
        _ = (y'*y'-2*x*y'-2*y')-(y*y-2*x*y-2*y) := by grind
        _ = 0 := by omega
    have hv' := (Int.mul_eq_zero.mp a).resolve_left he
    have hq' := (Int.mul_eq_zero.mp b).resolve_left he
    omega

theorem interior_slopes (x x' y B c : Int)
    (hv : 5*x'*x'-3*x'*y = 5*x*x-3*x*y)
    (hq : 5*x'*x'-4*x'*y+2*(B-c-5)*x' = 5*x*x-4*x*y+2*(B-c-5)*x)
    (hy : y = 6-B) (hne : x' ≠ x) : 5*(x'+x) = 3*y ∧ 3*y = 2*(1-c) := by
  have a : (x'-x)*(5*(x'+x)-3*y) = 0 := by
    calc
      _ = (5*x'*x'-3*x'*y)-(5*x*x-3*x*y) := by grind
      _ = 0 := by omega
  have b : (x'-x)*(5*(x'+x)-4*y+2*(B-c-5)) = 0 := by
    calc
      _ = (5*x'*x'-4*x'*y+2*(B-c-5)*x')-(5*x*x-4*x*y+2*(B-c-5)*x) := by grind
      _ = 0 := by omega
  have h := show x'-x ≠ 0 by omega
  have hv' := (Int.mul_eq_zero.mp a).resolve_left h
  have hq' := (Int.mul_eq_zero.mp b).resolve_left h
  omega

theorem root_exponent_gap (a a' A B c x x' y : Int)
    (ha : 2*a = A-c+x) (ha' : 2*a' = A-c+x') (hy : y = 6-B)
    (hV : 5*(x'+x) = 3*y) (hQ : 3*y = 2*(1-c)) (hneg : y < 0) :
    y ≤ -10 ∧ a+a'-(A-B+3) ≤ -6 := by
  omega

#print axioms square_mod_five
#print axioms square_145_int
#print axioms center_forms
#print axioms endpoint_slopes
#print axioms interior_slopes
#print axioms root_exponent_gap

end FiveSpineSingleThreeArithmetic
