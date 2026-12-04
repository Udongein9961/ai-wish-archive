import Lean

set_option warningAsError true

namespace FourSpineTwoLeavesArithmetic

def indicator (x y : Int) : Int := if x = y then 1 else 0

def correction (a c d : Int) : Int :=
  indicator a 3 * (c+5+indicator c 3) + indicator a 4 +
  indicator c 3 * (a+12) + 2*indicator c 4 + 14*indicator d 3 + 2*indicator d 4

def twiceQ (a c d : Int) : Int :=
  78+a^2+13*a+2*c^2+2*d^2+2*a*c+18*(c+d)+2*correction a c d

def variance (a c d : Int) : Int :=
  let x := a-3
  let z := c-3
  let w := d-3
  27*(x^2+1+z^2+w^2)-18*(-x-z+z*w)+6*(x*z-w)-2*x*w

def combined (a c d extra : Int) : Int :=
  9*a^2-390*a-864-9*(c+d)^2-28*a*c-2*a*(c+d)-432*(c+d)-36*extra

theorem combined_invariant (a c d : Int) :
    variance a c d - 18*twiceQ a c d = combined a c d (correction a c d) := by
  simp only [variance, twiceQ, combined]
  grind

theorem cross_count_two_steps (a c c' s extra extra' : Int) :
    combined (a-2) c' (s+2-c') extra' - combined a c (s-c) extra =
      4*(-7*((a-2)*c'-a*c)-10*a-8*s-19+9*(extra-extra')) := by
  simp only [combined]
  grind

theorem cross_count_one_step (c c' s extra extra' : Int) :
    combined 3 c' (s+1-c') extra' - combined 4 c (s-c) extra =
      4*(-7*(3*c'-4*c)-4*s-30+9*(extra-extra')) := by
  simp only [combined]
  grind

theorem third_point_bound (a s c' extra extra' : Int)
    (hc : 4 ≤ c') (he : extra ≤ a+14) (he' : 0 ≤ extra') (ha : 6 ≤ a)
    (h : 7*((a-2)*c'-3*a) = -10*a-8*s-19+9*(extra-extra')) : a+s ≤ 20 := by
  have lower := Int.mul_le_mul_of_nonneg_left hc (show 0 ≤ a-2 by omega)
  have rhs : (a-2)*4 = 4*a-8 := by omega
  rw [rhs] at lower
  omega

theorem third_point_small_bound (s c' extra extra' : Int)
    (hc : 4 ≤ c') (he : extra ≤ 19) (he' : 9 ≤ extra')
    (h : 7*(3*c'-12) = -4*s-30+9*(extra-extra')) : s ≤ 15 := by
  omega

theorem fourth_point_bound (a s d extra : Int)
    (ha : 6 ≤ a) (hs : 7 ≤ s) (he : extra ≤ 5)
    (h : 7*((a-2)*d) = 45*a-6*s-135+9*extra) : d ≤ 6 := by
  by_cases hd : d ≤ 6
  · exact hd
  · have lower := Int.mul_le_mul_of_nonneg_left (show 7 ≤ d by omega)
      (show 0 ≤ a-2 by omega)
    have rhs : (a-2)*7 = 7*a-14 := by omega
    rw [rhs] at lower
    omega

theorem fourth_point_negative (a s d extra : Int)
    (ha : 6 ≤ a) (hs : 7 ≤ s) (hd : 4 ≤ d ∧ d ≤ 6) (he : extra ≤ 5) :
    (3-d)*a+(8-2*d)*s-25-2*d+2*d^2+extra < 0 := by
  obtain h | h | h : d = 4 ∨ d = 5 ∨ d = 6 := by omega
  all_goals subst d <;> omega

theorem fourth_point_small_negative (j c extra : Int)
    (hj : 0 < j) (hc : j ≤ c-4) (he : extra ≤ 0) :
    2*(j*(j+2-c))+extra < 0 := by
  have lower := Int.mul_le_mul_of_nonneg_left (show j+2-c ≤ -2 by omega)
    (show 0 ≤ j by omega)
  have rhs : j*(-2) = -2*j := by omega
  rw [rhs] at lower
  omega

def thirdPointCandidates : List (Int × Int × Int) :=
  (List.range 14).flatMap fun a =>
    if a = 4 ∨ 6 ≤ a then
      (List.range 16).flatMap fun s =>
        if 7 ≤ s ∧ (if a = 4 then s ≤ 15 else a+s ≤ 20) then
          let a' := if a = 4 then 3 else a-2
          (List.range (s+a-a'+1)).filterMap fun c' =>
            let d' := s+a-a'-c'
            if 4 ≤ c' ∧ 4 ≤ d' then some ((a : Int), (s : Int), (c' : Int)) else none
        else []
    else []

def thirdPointTies : List (Int × Int × Int) :=
  thirdPointCandidates.filter fun (a,s,c') =>
    let a' := if a = 4 then 3 else a-2
    variance a 3 (s-3) == variance a' c' (s+a-a'-c')

set_option maxRecDepth 4096 in
theorem third_point_candidates : thirdPointCandidates.length = 201 := by decide

theorem third_point_ties : thirdPointTies = [(4,9,6), (6,11,4)] := by decide

theorem third_point_q8 :
    twiceQ 4 3 6 = 456 ∧ twiceQ 3 6 4 = 472 ∧
    twiceQ 6 3 8 = 608 ∧ twiceQ 4 4 9 = 612 := by decide

#print axioms combined_invariant
#print axioms cross_count_two_steps
#print axioms cross_count_one_step
#print axioms third_point_bound
#print axioms third_point_small_bound
#print axioms fourth_point_bound
#print axioms fourth_point_negative
#print axioms fourth_point_small_negative
#print axioms third_point_candidates
#print axioms third_point_ties
#print axioms third_point_q8

end FourSpineTwoLeavesArithmetic
