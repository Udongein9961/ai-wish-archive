import Lean

set_option warningAsError true

namespace SixSpineOmegaBoundaryArithmetic

theorem exceptional_weight_six (e k : Nat) (he : 3 ≤ e) (h : e+k ≤ 6) : k ≤ 3 := by
  omega

theorem exceptional_weight_seven (e k : Nat) (he : 4 ≤ e) (h : e+k ≤ 7) : k ≤ 3 := by
  omega

theorem exceptional_degree_two (e k j m : Nat) (h : e+k ≤ m)
    (hm : m ≤ e+5) (hj : 2*j ≤ k) : j ≤ 2 := by
  omega

theorem sixth_leading_exception (e k : Nat) (he : 6 ≤ e) (h : e+k ≤ 6) : e = 6 ∧ k = 0 := by
  omega

theorem two_six_exceptions_above_eleven (a b : Nat) (ha : 6 ≤ a) (hb : 6 ≤ b) : 11 < a+b := by
  omega

private def eisensteinProduct (x y : Int × Int) : Int × Int :=
  (x.1*y.1-x.2*y.2, x.1*y.2+x.2*y.1-x.2*y.2)

theorem sixth_boundary_scale :
    let v := eisensteinProduct (1,2) (1,2)
    eisensteinProduct (2,0) (eisensteinProduct (eisensteinProduct v v) v) = (-54,0) := by
  decide

theorem fourth_weight_endpoint_parity (K K' interior interior' ends ends' : Nat)
    (hEnds : ends ≤ 2) (hEnds' : ends' ≤ 2)
    (h : 2*K+2*interior+ends=2*K'+2*interior'+ends') : ends=1 ↔ ends'=1 := by
  omega

theorem fifth_weight_endpoint_parity (K z z' h h' interior interior' ends ends' : Int)
    (hZ : z%2=K%2) (hZ' : z'%2=K%2)
    (hEnds : 0 ≤ ends ∧ ends ≤ 2) (hEnds' : 0 ≤ ends' ∧ ends' ≤ 2)
    (he : z*z-4*h+2*(2*interior+ends)=z'*z'-4*h'+2*(2*interior'+ends')) :
    ends=1 ↔ ends'=1 := by
  let u := z/2
  let v := z'/2
  let r := K%2
  have hu : z=2*u+r := by unfold u r; omega
  have hv : z'=2*v+r := by unfold v r; omega
  have he₁ : z*z=4*(u*u+u*r)+r*r := by rw [hu]; grind
  have he₂ : z'*z'=4*(v*v+v*r)+r*r := by rw [hv]; grind
  rw [he₁,he₂] at he
  omega

theorem two_square_differences (a b c d t : Int) (h : a+b=t) (h' : c+d=t) :
    2*(a*a+b*b-c*c-d*d) = (a-b)^2-(c-d)^2 := by
  have hb : b=t-a := by omega
  have hd : d=t-c := by omega
  rw [hb,hd]
  grind

def fallingThree (x : Int) := x*(x-1)*(x-2)

theorem falling_cubes_at_common_sum (a b c d t : Int) (h : a+b=t) (h' : c+d=t) :
    4*(fallingThree a+fallingThree b-fallingThree c-fallingThree d) =
      3*(t-2)*((a-b)^2-(c-d)^2) := by
  have hb : b=t-a := by omega
  have hd : d=t-c := by omega
  rw [hb,hd]
  dsimp [fallingThree]
  grind

#print axioms exceptional_weight_six
#print axioms exceptional_weight_seven
#print axioms exceptional_degree_two
#print axioms sixth_leading_exception
#print axioms two_six_exceptions_above_eleven
#print axioms sixth_boundary_scale
#print axioms fourth_weight_endpoint_parity
#print axioms fifth_weight_endpoint_parity
#print axioms two_square_differences
#print axioms falling_cubes_at_common_sum

end SixSpineOmegaBoundaryArithmetic
