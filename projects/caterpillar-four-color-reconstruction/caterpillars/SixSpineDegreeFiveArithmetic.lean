import Lean

set_option warningAsError true

namespace SixSpineDegreeFiveArithmetic

def words : Nat → List (List Nat)
  | 0 => [[]]
  | n + 1 => (words n).flatMap fun tail =>
    ((List.range 4).filter fun c => tail.head? != some c).map (fun c => c :: tail)

def zeroMask : List Nat → Nat
  | [] => 0
  | c :: tail => (if c = 0 then 1 else 0) + 2 * zeroMask tail

def cheapWords : List (Nat × Nat) :=
  ((words 6).filter fun w => w.sum ≤ 5).map (fun w => (zeroMask w, w.sum))

def smallMaskFacts : List (Nat × Nat × Nat) := (List.range 64).filterMap fun mask =>
  let costs := (cheapWords.filter fun row => row.1 = mask).map Prod.snd
  if costs.isEmpty then none
  else
    let least := costs.foldl min 6
    some (mask, least, (costs.filter (· = least)).length)

set_option maxRecDepth 16384 in
theorem small_zero_word_table : smallMaskFacts =
    [(5, 5, 1), (10, 5, 2), (17, 5, 1), (18, 5, 2), (20, 5, 2),
     (21, 3, 1), (34, 5, 1), (37, 4, 2), (40, 5, 1), (41, 4, 2), (42, 3, 1)] :=
  by decide +kernel

theorem four_templates (a b c d e f : Nat) (ha : 1 ≤ a) (hf : 1 ≤ f)
    (h : b + d = 0 ∨ b + e = 0 ∨ c + e = 0 ∨ a + c + e = 2 ∨ b + d + f = 2) :
    (b = 0 ∧ d = 0) ∨ (c = 0 ∧ e = 0) ∨ (b = 0 ∧ e = 0) ∨
    (a = 1 ∧ c = 1 ∧ e = 0) ∨ (a = 1 ∧ c = 0 ∧ e = 1) ∨
    (f = 1 ∧ d = 1 ∧ b = 0) ∨ (f = 1 ∧ d = 0 ∧ b = 1) := by
  omega

def leafPeriod (m : Nat) : Bool :=
  (List.range m).all fun x => x^5 % m == 0 || x^12 % m == 1

theorem finite_periods : ([7, 9, 13, 16].all leafPeriod) = true := by decide +kernel

theorem two_increment_mod_six (x : Int) :
    (x + 12) * (x + 11) - x * (x - 1) = 12 * (2*x + 11) := by
  grind

#print axioms small_zero_word_table
#print axioms four_templates
#print axioms finite_periods
#print axioms two_increment_mod_six

end SixSpineDegreeFiveArithmetic
