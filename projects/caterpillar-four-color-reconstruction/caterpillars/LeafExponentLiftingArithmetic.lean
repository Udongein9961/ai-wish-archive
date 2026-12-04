import Lean

set_option warningAsError true

namespace LeafExponentLiftingArithmetic

theorem power_through_degree_two (z : Int) (n : Nat) :
    ∃ c r : Int, 2*c = (n : Int)*((n : Int)-1) ∧
      (1+z)^n = 1+(n : Int)*z+c*z*z+r*z*z*z := by
  induction n with
  | zero =>
    exact ⟨0,0,by decide,by simp⟩
  | succ n ih =>
    obtain ⟨c,r,hc,hr⟩ := ih
    refine ⟨c+n,r+c+r*z,?_,?_⟩
    · simp only [Int.natCast_succ]
      grind
    · rw [Int.pow_succ,hr]
      simp only [Int.natCast_succ]
      grind

theorem four_local_taylor_factors (p a b c d r s t u : Int) :
    ∃ w : Int, (1+p*a+p*p*r)*(1+p*b+p*p*s)*(1+p*c+p*p*t)*
        (1+p*d+p*p*u) = 1+p*(a+b+c+d)+p*p*w := by
  let x := a+p*r
  let y := b+p*s
  let z := c+p*t
  let v := d+p*u
  refine ⟨r+s+t+u+x*y+x*z+x*v+y*z+y*v+z*v+
    p*(x*y*z+x*y*v+x*z*v+y*z*v)+p*p*x*y*z*v,?_⟩
  dsimp [x,y,z,v]
  grind

theorem odd_power_step (p : Nat) (k : Int) (h : (p : Int) = 2*k+1) (u : Int) :
    ∃ r : Int, (1+(p : Int)*u)^p = 1+(p : Int)*(p : Int)*u+
      (p : Int)*(p : Int)*(p : Int)*u*u*r := by
  obtain ⟨c,r,hc,hr⟩ := power_through_degree_two ((p : Int)*u) p
  have hcoeff : c = (p : Int)*k := by grind
  refine ⟨k+r*u,?_⟩
  rw [hr,hcoeff]
  grind

theorem product_clears_one_digit (p w u v a b : Int)
    (hu : u = 1+p*w*a) (hv : v = 1+p*w*b) :
    u*v = 1+p*w*(a+b)+p*p*w*w*a*b := by
  rw [hu,hv]
  grind

#print axioms power_through_degree_two
#print axioms four_local_taylor_factors
#print axioms odd_power_step
#print axioms product_clears_one_digit

end LeafExponentLiftingArithmetic
