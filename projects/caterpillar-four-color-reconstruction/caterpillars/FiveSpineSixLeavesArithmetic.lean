import Lean

set_option warningAsError true

namespace FiveSpineSixLeavesArithmetic

theorem square_even (n : Nat) (h : (n*n) % 2 = 0) : n % 2 = 0 := by
  rw [Nat.mul_mod] at h
  obtain hz | ho : n % 2 = 0 ∨ n % 2 = 1 := by omega
  · exact hz
  · simp [ho] at h

theorem square_ten_nat (y x : Nat) (h : x*x = 10*(y*y)) : x = 0 ∧ y = 0 := by
  induction y using Nat.strongRecOn generalizing x with
  | ind y ih =>
      by_cases hy : y = 0
      · subst y
        simp at h
        exact ⟨(Nat.mul_eq_zero.mp h).elim id id, rfl⟩
      · have xEven : x % 2 = 0 := square_even x (by omega)
        let xHalf := x / 2
        have hx : x = 2*xHalf := by dsimp [xHalf]; omega
        have stretchX : x*x = 4*(xHalf*xHalf) := by
          calc
            x*x = (2*xHalf)*(2*xHalf) := congrArg (fun n : Nat => n*n) hx
            _ = 4*(xHalf*xHalf) := by grind
        have yEven : y % 2 = 0 := square_even y (by omega)
        let yHalf := y / 2
        have hy' : y = 2*yHalf := by dsimp [yHalf]; omega
        have stretchY : y*y = 4*(yHalf*yHalf) := by
          calc
            y*y = (2*yHalf)*(2*yHalf) := congrArg (fun n : Nat => n*n) hy'
            _ = 4*(yHalf*yHalf) := by grind
        have shrunk : xHalf*xHalf = 10*(yHalf*yHalf) := by omega
        have hsmaller : yHalf < y := by dsimp [yHalf]; omega
        have zero := ih yHalf hsmaller xHalf shrunk
        omega

theorem square_ten_int (x y : Int) (h : x*x = 10*(y*y)) : x = 0 ∧ y = 0 := by
  have hn := congrArg Int.natAbs h
  simp only [Int.natAbs_mul] at hn
  have hnum : (10 : Int).natAbs = 10 := by decide
  rw [hnum] at hn
  have hz := square_ten_nat y.natAbs x.natAbs hn
  exact ⟨Int.natAbs_eq_zero.mp hz.1, Int.natAbs_eq_zero.mp hz.2⟩

theorem orthogonal_degeneracy (p r q s : Int)
    (he : p*q+r*s = 0) (hf : p*q-3*p*s-3*r*q-r*s = 0) :
    (p = 0 ∧ r = 0) ∨ (q = 0 ∧ s = 0) := by
  by_cases hs : s = 0
  · by_cases hq : q = 0
    · exact Or.inr ⟨hq, hs⟩
    · subst s
      simp at he hf
      have hp : p = 0 := (Int.mul_eq_zero.mp he).resolve_right hq
      subst p
      simp at hf
      have hr0 : 3*r = 0 := (Int.mul_eq_zero.mp hf).resolve_right hq
      have hr : r = 0 := by omega
      exact Or.inl ⟨rfl, hr⟩
  · have ident : (3*r*r-2*p*r-3*p*p)*s =
        p*(p*q-3*p*s-3*r*q-r*s) - (p-3*r)*(p*q+r*s) := by grind
    rw [he, hf] at ident
    have hz : 3*r*r-2*p*r-3*p*p = 0 := (Int.mul_eq_zero.mp (by simpa using ident)).resolve_right hs
    have square : (3*r-p)*(3*r-p) = 10*(p*p) := by
      calc
        (3*r-p)*(3*r-p) = 10*(p*p)+3*(3*r*r-2*p*r-3*p*p) := by grind
        _ = 10*(p*p) := by rw [hz]; simp
    obtain ⟨hr, hp⟩ := square_ten_int _ _ square
    exact Or.inl ⟨hp, by omega⟩

theorem paired_forms (u v u' v' : Int)
    (he : u'*u'+v'*v' = u*u+v*v)
    (hf : u'*u'-6*u'*v'-v'*v' = u*u-6*u*v-v*v) :
    (u' = u ∧ v' = v) ∨ (u' = -u ∧ v' = -v) := by
  have e : (u'-u)*(u'+u)+(v'-v)*(v'+v) = 0 := by
    calc
      (u'-u)*(u'+u)+(v'-v)*(v'+v) = u'*u'+v'*v'-(u*u+v*v) := by grind
      _ = 0 := by omega
  have f : (u'-u)*(u'+u)-3*(u'-u)*(v'+v)-3*(v'-v)*(u'+u)-(v'-v)*(v'+v) = 0 := by
    calc
      _ = u'*u'-6*u'*v'-v'*v'-(u*u-6*u*v-v*v) := by grind
      _ = 0 := by omega
  rcases orthogonal_degeneracy (u'-u) (v'-v) (u'+u) (v'+v) e f with h | h
  · exact Or.inl ⟨by omega, by omega⟩
  · exact Or.inr ⟨by omega, by omega⟩

theorem defect_cancellation (u v u' v' chi chi' : Int)
    (hup : u % 2 = u' % 2) (hvp : v % 2 = v' % 2)
    (hd : -1 ≤ chi-chi' ∧ chi-chi' ≤ 1)
    (he : u*u+v*v+2*chi = u'*u'+v'*v'+2*chi') : chi = chi' := by
  let a := (u'-u)/2
  let b := (v'-v)/2
  have ha : u' = u+2*a := by dsimp [a]; omega
  have hb : v' = v+2*b := by dsimp [b]; omega
  have diff : u'*u'+v'*v'-(u*u+v*v) = 4*(a*(u+a)+b*(v+b)) := by
    rw [ha, hb]
    grind
  omega

theorem fixed_even_order (x x' y e e' : Int)
    (hpar : x % 2 = x' % 2) (he : -1 ≤ e'-e ∧ e'-e ≤ 1)
    (hv : 5*(x'*x')-3*x'*y = 5*(x*x)-3*x*y)
    (hq : x'*x'-x'*y+2*e' = x*x-x*y+2*e) :
    x' = x ∨ (y = 0 ∧ x' = -x) := by
  by_cases hx : x' = x
  · exact Or.inl hx
  · have hf : (x'-x)*(5*(x'+x)-3*y) = 0 := by
      calc
        _ = (5*(x'*x')-3*x'*y)-(5*(x*x)-3*x*y) := by grind
        _ = 0 := by omega
    have hs := (Int.mul_eq_zero.mp hf).resolve_left (show x'-x ≠ 0 by omega)
    have hy : (x'-x)*y = 5*(e'-e) := by
      have hd : (x'-x)*(x'+x-y) + 2*(e'-e) = 0 := by
        calc
          _ = (x'*x'-x'*y+2*e')-(x*x-x*y+2*e) := by grind
          _ = 0 := by omega
      have ident : 5*((x'-x)*(x'+x-y)+2*(e'-e)) =
          (x'-x)*(5*(x'+x)-3*y)-2*((x'-x)*y)+10*(e'-e) := by grind
      rw [hs, hd] at ident
      simp at ident
      omega
    let half := (x'-x)/2
    have hhalf : x'-x = 2*half := by dsimp [half]; omega
    have hprod : (x'-x)*y = 2*(half*y) := by rw [hhalf]; grind
    have heq : e' = e := by omega
    rw [heq] at hy
    simp at hy
    have hy0 := (Int.mul_eq_zero.mp hy).resolve_left (show x'-x ≠ 0 by omega)
    exact Or.inr ⟨hy0, by omega⟩

#print axioms square_ten_int
#print axioms orthogonal_degeneracy
#print axioms paired_forms
#print axioms defect_cancellation
#print axioms fixed_even_order

end FiveSpineSixLeavesArithmetic
