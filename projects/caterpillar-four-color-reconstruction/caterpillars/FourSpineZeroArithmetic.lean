import Lean

set_option warningAsError true

namespace FourSpineZeroArithmetic

def ind (x y : Int) : Int := if x = y then 1 else 0

def defect (a c d : Int) : Int :=
  a - ind a 1 * (1+ind c 2) - 2*ind c 1 - ind a 2*ind c 1 - ind d 3

def correction (a c d : Int) : Int :=
  ind a 1*(c+3) + ind a 2 + ind c 1*(a+6) + 2*ind c 2 + 5*ind d 3 + ind d 4 +
    5*ind (a+c) 3 + ind (a+c) 4

def twiceQ (a c d extra : Int) : Int :=
  c*(c-1)+d*(d-1)+8*a+6*(c+d)+16+2*extra

def variance (a c d : Int) : Int :=
  let x := a-3
  let z := c-3
  let w := d-3
  27*(x^2+9+z^2+w^2)-18*(-3*x-3*z+z*w)+6*(x*z-3*w)-2*x*w

def elimination (a c d extra : Int) : Int :=
  5*a^2+(4*(a+c+d)-27)*a+2*(a+6)*c-18*extra

theorem q6_elimination (a c d extra : Int) :
    variance a c d - 36*twiceQ a c d extra =
      4*elimination a c d extra-9*(a+c+d)^2-300*(a+c+d) := by
  simp only [variance, twiceQ, elimination]
  grind

theorem q6_change (a c d h c' extra extra' : Int) :
    twiceQ (a+h) c' (c+d-h-c') extra' - twiceQ a c d extra =
      2*(c*d-c'*(c+d-h-c')-h*(c+d)+extra'-extra)+h*(h+3) := by
  simp only [twiceQ]
  grind

theorem elimination_change (a c d h c' extra extra' : Int) :
    elimination (a+h) c' (c+d-h-c') extra' - elimination a c d extra =
      h*(10*a+5*h+4*(a+c+d)-27)+2*((a+h+6)*c'-(a+6)*c)-18*(extra'-extra) := by
  simp only [elimination]
  grind

theorem fixed_endpoint_variance (a c d r : Int) :
    variance (a-r) (c+r) d - variance a c d = 16*r*(3*(c-a+r)-(d-3)) := by
  simp only [variance]
  grind

theorem advancing_to_third_leaf_bound (a c d extra : Int)
    (ha : 3 ≤ a) (hc : 2 ≤ c) (hd : 4 ≤ d) (he : extra ≤ 7)
    (heq : 10*a+4*(a+c+d)-22+2*c+2*((a+7)*(d-4)) = 18*extra) :
    a+c+d ≤ 28 := by
  have hp := Int.mul_nonneg (show 0 ≤ a+7 by omega) (show 0 ≤ d-4 by omega)
  omega

theorem narrowing_same_first (a r difference : Int) (ha : 3 ≤ a)
    (hr : 0 < r) (hd : difference ≤ 1) (h : (a+6)*r = 9*difference) :
    a = 3 ∧ r = 1 ∧ difference = 1 := by
  have ha1 := Int.mul_le_mul_of_nonneg_left (show 1 ≤ r by omega) (show 0 ≤ a+6 by omega)
  have hr1 := Int.mul_le_mul_of_nonneg_right (show 9 ≤ a+6 by omega) (show 0 ≤ r by omega)
  simp only [Int.mul_one] at ha1
  omega

theorem product_after_single_leaf (a h c d extra extra' : Int)
    (hQ : twiceQ (a+h) 1 (c+d-h-1) extra' = twiceQ a c d extra) :
    2*((c-h-1)*(d-h-1)) = h*(h-1)-2*(extra'-extra) := by
  have hchange := q6_change a c d h 1 extra extra'
  rw [hQ] at hchange
  grind

theorem distinct_family_no_integer_collision (a : Int) : 16*a-70 ≠ 0 := by
  omega

def fixedTotal (T : Nat) : List (Int × Int × Int) :=
  (List.range T).flatMap fun a => (List.range (T-a)).filterMap fun c =>
    let d := T-a-c
    if 1 ≤ a ∧ 1 ≤ c ∧ 3 ≤ d ∧ 3 ≤ defect a c d then some (a,c,d) else none

def sig (x : Int × Int × Int) : Int × Int × Int :=
  let (a,c,d) := x
  (defect a c d, elimination a c d (correction a c d), twiceQ a c d (correction a c d))

def duplicateKeys {α β : Type} [BEq β] : List (α × β) → List (α × α)
  | [] => []
  | (x,k) :: rest =>
      (rest.filterMap fun (y,l) => if k == l then some (x,y) else none) ++ duplicateKeys rest

def ties (T : Nat) : List ((Int × Int × Int) × (Int × Int × Int)) :=
  duplicateKeys ((fixedTotal T).map fun result => (result, sig result))

set_option maxRecDepth 32768 in
set_option maxHeartbeats 3000000 in
theorem bounded_ties : (List.range 29).flatMap ties = [((3,3,5),(3,4,4))] := by decide +kernel

#print axioms q6_elimination
#print axioms q6_change
#print axioms elimination_change
#print axioms fixed_endpoint_variance
#print axioms advancing_to_third_leaf_bound
#print axioms narrowing_same_first
#print axioms product_after_single_leaf
#print axioms distinct_family_no_integer_collision
#print axioms bounded_ties

end FourSpineZeroArithmetic
