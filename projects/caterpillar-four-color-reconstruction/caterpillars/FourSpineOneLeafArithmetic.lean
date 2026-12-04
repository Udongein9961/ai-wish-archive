import Lean

set_option warningAsError true

namespace FourSpineOneLeafArithmetic

def variance (a c d : Int) : Int :=
  let x := a-3
  let z := c-3
  let w := d-3
  27*(x^2+4+z^2+w^2)-18*(-2*x-2*z+z*w)+6*(x*z-2*w)-2*x*w

def correction (a c d : Int) : Int :=
  (if a = 2 then c+4 else 0) + (if a = 3 then 1 else 0) +
  (if c = 2 then a+9 else 0) + (if c = 3 then 2 else 0) +
  (if d = 3 then 7 else 0) + (if d = 4 then 1 else 0) +
  (if a = 2 ∧ c = 2 then 6 else 0) +
  (if (a = 2 ∧ c = 3) ∨ (a = 3 ∧ c = 2) then 1 else 0)

def twiceQ (a c d : Int) : Int := 38+10*a+9*(c+d)+c^2+d^2+2*correction a c d

def combined (a s c extra : Int) : Int :=
  27*a^2-498*a-9*s^2-2*a*s-438*s+(8*a+24)*c-837-72*extra

theorem combined_invariant (a c d : Int) :
    variance a c d - 36*twiceQ a c d = combined a (c+d) c (correction a c d) := by
  simp only [variance, twiceQ, combined]
  grind

theorem combined_shift (a s c c' h extra extra' : Int) :
    combined (a+h) (s-h) c' extra' - combined a s c extra =
      h*(56*a+16*s+20*h-60) + 8*((a+h+3)*c'-(a+3)*c) - 72*(extra'-extra) := by
  unfold combined
  grind

theorem variance_shift (a c d r : Int) :
    variance a (c+r) (d-r) - variance a c d = 8*r*(9*(c-d+r)+a+3) := by
  unfold variance
  grind

theorem d_branch_bound (a s d extra : Int) (ha : 3 ≤ a) (hd : 4 ≤ d) (he : extra ≤ 7)
    (hz : 24*s+24*a-168+8*((a+3)*d) = 72*extra) : a+s ≤ 28 := by
  have hn := Int.mul_nonneg (show 0 ≤ a+3 by omega) (show 0 ≤ d by omega)
  omega

theorem e_branch_positive (a c d extra : Int)
    (ha : 3 ≤ a) (hc : 4 ≤ c) (hd : 4 ≤ d) (he : 2 ≥ extra) :
    0 < a+22-4*c+(c-4)*d-extra := by
  have hn := Int.mul_le_mul_of_nonneg_left hd (show 0 ≤ c-4 by omega)
  have hex : (c-4)*4 = 4*c-16 := by omega
  rw [hex] at hn
  omega

theorem e_branch_bound (a s extra : Int) (he : 1 ≤ extra)
    (hz : 4*(a+s)-103+9*extra = 0) : a+s ≤ 23 := by
  omega

theorem small_endpoint_bound (s c i j k : Int)
    (hc : 0 ≤ c) (hi : 0 ≤ i) (hj : 0 ≤ j) (hk : k ≤ 1)
    (hz : -552+32*c+16*s+216*i+72*j-72*k = 0) : s ≤ 39 := by
  omega

def separated (a c d a' c' d' : Int) : Bool :=
  variance a c d != variance a' c' d' || twiceQ a c d != twiceQ a' c' d'

def sameBranchChecks : Bool := [1, 2, 3].all fun (k : Int) =>
  (List.range 14).all fun cn => (List.range 14).all fun dn =>
    let c : Int := cn
    let d : Int := dn
    let c' := d-k
    let d' := c+k
    if 3 ≤ c ∧ 4 ≤ d ∧ 3 ≤ c' ∧ c' ≤ 13 ∧ 4 ≤ d' ∧ d' ≤ 13 ∧ c' ≠ c then
      separated (9*k-3) c d (9*k-3) c' d'
    else true

def dBranchChecks : Bool := (List.range 22).all fun an =>
  (List.range 26).all fun sn => (List.range 25).all fun cn =>
    let a : Int := an
    let s : Int := sn
    let c : Int := cn
    if 3 ≤ a ∧ 7 ≤ s ∧ a+s ≤ 28 ∧ 3 ≤ c ∧ c ≤ s-4 then
      separated a c (s-c) (a+1) (s-4) 3
    else true

def eBranchChecks : Bool := (List.range 16).all fun an => (List.range 21).all fun sn =>
  let a : Int := an
  let s : Int := sn
  if 3 ≤ a ∧ 8 ≤ s ∧ a+s ≤ 23 then separated a 3 (s-3) (a+2) 2 (s-4)
  else true

def smallEndpointChecks : Bool := (List.range 40).all fun sn => (List.range 36).all fun cn =>
  let s : Int := sn
  let c : Int := cn
  if 7 ≤ s ∧ 3 ≤ c ∧ c ≤ s-4 then separated 2 c (s-c) 3 2 (s-3) else true

set_option maxRecDepth 4096 in
theorem same_branch_checked : sameBranchChecks = true := by decide

set_option maxRecDepth 4096 in
set_option maxHeartbeats 0 in
theorem d_branch_checked : dBranchChecks = true := by decide

set_option maxRecDepth 4096 in
theorem e_branch_checked : eBranchChecks = true := by decide

set_option maxRecDepth 4096 in
theorem small_endpoint_checked : smallEndpointChecks = true := by decide

theorem fixed_pairs_checked : separated 2 3 4 4 2 3 = true ∧ separated 2 3 3 3 2 3 = true := by
  decide

#print axioms combined_invariant
#print axioms combined_shift
#print axioms variance_shift
#print axioms d_branch_bound
#print axioms e_branch_positive
#print axioms e_branch_bound
#print axioms small_endpoint_bound
#print axioms same_branch_checked
#print axioms d_branch_checked
#print axioms e_branch_checked
#print axioms small_endpoint_checked
#print axioms fixed_pairs_checked

end FourSpineOneLeafArithmetic
