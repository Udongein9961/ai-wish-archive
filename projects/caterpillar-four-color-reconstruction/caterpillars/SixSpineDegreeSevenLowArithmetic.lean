import Lean

set_option warningAsError true

namespace SixSpineDegreeSevenLowArithmetic

def words : Nat → List (List Nat)
  | 0 => [[]]
  | n + 1 => (words n).flatMap fun tail =>
    ((List.range 4).filter fun c => tail.head? != some c).map (fun c => c :: tail)

def zeroMask : List Nat → Nat
  | [] => 0
  | c :: tail => (if c = 0 then 1 else 0) + 2 * zeroMask tail

def cheapWords : List (Nat × Nat) :=
  ((words 6).filter fun w => w.sum ≤ 7).map (fun w => (zeroMask w, w.sum))

def smallMaskFacts : List (Nat × Nat × Nat) := (List.range 64).filterMap fun mask =>
  let costs := (cheapWords.filter fun row => row.1 = mask).map Prod.snd
  if costs.isEmpty then none
  else
    let least := costs.foldl min 8
    some (mask, least, (costs.filter (· = least)).length)

set_option maxRecDepth 16384 in
theorem small_zero_word_table :
    smallMaskFacts =
    [(1,7,1),(2,7,2),(4,7,2),(5,5,1),(8,7,2),(9,6,4),(10,5,2),
     (16,7,2),(17,5,1),(18,5,2),(20,5,2),(21,3,1),(32,7,1),
     (33,6,2),(34,5,1),(36,6,4),(37,4,2),(40,5,1),(41,4,2),(42,3,1)] :=
  by decide +kernel

theorem large_alternating_zero_mask (a b c : Nat)
    (ha : 1 ≤ a) (hbc : 2 ≤ b + c) (h : 6 ≤ a ∨ 6 ≤ b ∨ 6 ≤ c) :
    9 < 3 + a + b + c := by omega

theorem parity_affine_split (n r : Int) :
    (r + 6*n = (r + 6*(n%2)) + 12*(n/2)) ∧ (n%2 = 0 ∨ n%2 = 1) := by omega

def leafPeriod (m : Nat) : Bool :=
  (List.range m).all fun x => x^6 % m == 0 || x^6 % m == 1

theorem finite_periods : ([7,9].all leafPeriod) = true := by decide +kernel

theorem two_increment_mod_three (x : Int) :
    (x + 6) * (x + 5) - x * (x - 1) = 6 * (2*x + 5) := by grind

#print axioms small_zero_word_table
#print axioms large_alternating_zero_mask
#print axioms parity_affine_split
#print axioms finite_periods
#print axioms two_increment_mod_three

end SixSpineDegreeSevenLowArithmetic
