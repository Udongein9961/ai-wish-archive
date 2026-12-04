import Std

namespace FiveLongerSpineArithmetic

private def properWords : Nat → Nat → List (List Nat)
  | 0, _ => [[]]
  | n + 1, previous =>
    [0, 1, 2, 3].flatMap fun c =>
      if c = previous then [] else (properWords n c).map (c :: ·)

private def zeroMask (word : List Nat) : Nat :=
  word.foldl (fun mask c => 2 * mask + if c = 0 then 1 else 0) 0

private def maskMinima : List (Nat × Nat × Nat × Nat) :=
  let words := properWords 5 4
  (List.range 32).filterMap fun mask =>
    let weights := (words.filter (fun w => zeroMask w == mask)).map List.sum
    weights.min?.map fun least =>
      (mask, least, weights.count least, weights.count (least + 1))

set_option maxRecDepth 4096 in
/-- Each row gives a zero-position mask, the minimum positive weight, and its first two counts. -/
theorem fiveZeroMaskMinima : maskMinima =
    [(0, 7, 1, 3), (1, 6, 2, 6), (2, 5, 1, 3), (4, 6, 4, 8), (5, 4, 2, 4),
     (8, 5, 1, 3), (9, 4, 2, 4), (10, 3, 1, 3), (16, 6, 2, 6), (17, 4, 1, 2),
     (18, 4, 2, 4), (20, 4, 2, 4), (21, 2, 1, 2)] := by
  decide

theorem thirteenZeroPositions (a b c d e f : Int)
    (ha : 2 ≤ a) (hb : a + 2 ≤ b) (hc : b + 2 ≤ c)
    (hd : c + 2 ≤ d) (he : d + 2 ≤ e) (hf : e + 2 ≤ f)
    (hg : f ≤ 12) :
    a = 2 ∧ b = 4 ∧ c = 6 ∧ d = 8 ∧ e = 10 ∧ f = 12 := by
  omega

theorem fiveDegreeSixNextBound (x : Int) (hx : 3 ≤ x) :
    x + 5 + (if x = 3 then 1 else 0) ≥ 9 := by
  split <;> omega

theorem fiveDegreeSevenNextBound (b d : Int) (hb : 3 ≤ b) (hd : 3 ≤ d) :
    b + d + 3 ≥ 9 := by
  omega

theorem twoEvenZerosAtWeightSix (b d : Int) (h : b + d = 3) : b ≤ 1 ∨ d ≤ 1 := by
  omega

theorem twoEndZerosAtWeightSix (a e : Int) (ha : 1 ≤ a) (he : 1 ≤ e)
    (h : a + e = 2) : a = 1 ∧ e = 1 := by
  omega

theorem threeOddZerosAtWeightSix (a c e : Int)
    (ha : 1 ≤ a) (hc : 1 ≤ c) (he : 1 ≤ e) (hEnds : 3 ≤ a + e)
    (h : a + c + e = 4) : c = 1 ∧ (a = 1 ∨ e = 1) := by
  omega

theorem modSevenUnits : ∀ x : Fin 7, x.val ≠ 0 → x.val ^ 6 % 7 = 1 := by
  decide

theorem modSevenPeriod (x : Fin 7) (hx : x.val ≠ 0) (n : Nat) :
    x.val ^ (n + 6) % 7 = x.val ^ n % 7 := by
  rw [Nat.pow_add, Nat.mul_mod, modSevenUnits x hx, Nat.mul_one, Nat.mod_mod]

#print axioms thirteenZeroPositions
#print axioms fiveZeroMaskMinima
#print axioms fiveDegreeSixNextBound
#print axioms fiveDegreeSevenNextBound
#print axioms twoEvenZerosAtWeightSix
#print axioms twoEndZerosAtWeightSix
#print axioms threeOddZerosAtWeightSix
#print axioms modSevenUnits
#print axioms modSevenPeriod

end FiveLongerSpineArithmetic
