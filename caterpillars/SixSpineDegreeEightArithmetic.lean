import Lean

set_option warningAsError true

namespace SixSpineDegreeEightArithmetic

private def maskTable : List (Nat × Nat × Nat) :=
  [(0,9,2),(1,7,1),(2,7,2),(4,7,2),(5,5,1),(8,7,2),(9,6,4),(10,5,2),
   (16,7,2),(17,5,1),(18,5,2),(20,5,2),(21,3,1),(32,7,1),(33,6,2),
   (34,5,1),(36,6,4),(37,4,2),(40,5,1),(41,4,2),(42,3,1)]

private def maskWeight (leaves : List Nat) (mask : Nat) : Nat :=
  (leaves.zipIdx.map fun (x,i) => if mask.testBit i then x else 0).sum

private def leading (leaves : List Nat) : Nat × Nat :=
  let rows := maskTable.map fun (mask,weight,copies) => (weight + maskWeight leaves mask,copies)
  let d := (rows.map Prod.fst).foldl min 9
  (d, ((rows.filter fun (w,_) => w = d).map Prod.snd).sum)

private def choices : List Nat := [1,2,3]

private def vectors : Nat → List (List Nat)
  | 0 => [[]]
  | n + 1 => choices.flatMap fun i => (vectors n).map (i :: ·)

set_option maxRecDepth 65536 in
set_option maxHeartbeats 0 in
theorem leading_coefficient_bound :
    ((vectors 6).all fun x =>
      let (d,j) := leading x
      d != 8 || (j ≥ 1 && j ≤ 16 && j != 15)) = true := by decide +kernel

theorem single_or_double_zero_of_degree_ten (a b w : Nat)
    (ha : 5 ≤ a) (hb : 1 ≤ b) (hw : 5 ≤ w) : 10 < a + b + w := by omega

theorem alternating_zeros_of_degree_ten (a b c : Nat)
    (ha : 5 ≤ a) (hb : 1 ≤ b) (hc : 1 ≤ c) (h : 3 + a + b + c ≤ 10) :
    a = 5 ∧ b = 1 ∧ c = 1 := by omega

theorem pair_of_ones_is_below_eight (a b : Nat)
    (ha : a = 1) (hb : b = 1) : 5 + a + b < 8 := by omega

theorem sixth_step_binomial (x : Int) :
    (x + 6) * (x + 5) - x * (x - 1) = 6 * (2*x + 5) := by grind

theorem periodic_after_parity (r n : Int) :
    r + 6*n = (r + 6*(n%2)) + 12*(n/2) := by omega

theorem two_end_high_separation (s w : Int)
    (hV : 720 * s + 432 * w = 0) (h12 : 10 * s + 8 * w = 0) :
    s = 0 ∧ w = 0 := by omega

theorem two_end_low_separation (s w : Int)
    (hV : 720 * s + 432 * w = 0) (hs : s = 0 ∨ s = -w) :
    s = 0 ∧ w = 0 := by omega

theorem low_correction_decodes (o i p j : Nat)
    (ho : o ≤ 2) (hp : p ≤ 2) (heq : o + 3*i = p + 3*j) :
    o = p ∧ i = j := by omega

theorem one_inner_mod_three (r s a : Int)
    (hr : r % 3 = 0) (ha : (a+1) % 3 ≠ 0) (h : r*s = 2*(a+1)) : False := by
  have hdiv : r = 3*(r/3) := by omega
  have hprod : 3*((r/3)*s) = 2*(a+1) := by grind
  omega

theorem one_inner_last (s w : Int) (hw : w % 3 = 0) : 3*s + w - 2 ≠ 0 := by omega

#print axioms leading_coefficient_bound
#print axioms single_or_double_zero_of_degree_ten
#print axioms alternating_zeros_of_degree_ten
#print axioms pair_of_ones_is_below_eight
#print axioms sixth_step_binomial
#print axioms periodic_after_parity
#print axioms two_end_high_separation
#print axioms two_end_low_separation
#print axioms low_correction_decodes
#print axioms one_inner_mod_three
#print axioms one_inner_last

end SixSpineDegreeEightArithmetic
