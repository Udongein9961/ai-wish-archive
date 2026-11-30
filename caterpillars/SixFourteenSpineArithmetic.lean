import Std

set_option warningAsError true

namespace SixFourteenSpineArithmetic

private abbrev Stat := Nat × Nat × Nat

private def colors : List Nat := [0, 1, 2, 3]

private def leastWeight (leaves color : Nat) : Nat :=
  if color = 0 then leaves else color

private def firstRaise (leaves color : Nat) : Nat :=
  if color = 1 then 0 else leaves

private def combine (xs : List Stat) : Stat :=
  let weight := ((xs.map Prod.fst).min?).getD 0
  let count := (xs.map fun (w, a, _) => if w = weight then a else 0).sum
  let next := (xs.map fun (w, a, b) =>
    if w = weight then b else if w = weight + 1 then a else 0).sum
  (weight, count, next)

private def advance (states : List Stat) (leaves : Nat) : List Stat :=
  colors.map fun c =>
    let (w, a, b) := combine ((colors.zip states).filterMap fun (d, x) =>
      if c = d then none else some x)
    (w + leastWeight leaves c, a, b + a * firstRaise leaves c)

private def leading : List Nat → Stat
  | [] => (0, 1, 0)
  | leaves :: tail =>
    combine (tail.foldl advance (colors.map fun c =>
      (leastWeight leaves c, 1, firstRaise leaves c)))

private def minimalDeviation (i : Nat) : List Nat :=
  (List.range 14).map fun j =>
    (if j = 0 ∨ j = 13 then 1 else 0) + (if j = 2 * i then 1 else 0)

theorem fourteenDeviations :
    (List.range 7).map (leading ∘ minimalDeviation) =
      [(8, 1, 23), (8, 1, 21), (8, 1, 19), (8, 1, 17),
       (8, 1, 15), (8, 1, 13), (8, 1, 11)] := by
  decide +kernel

theorem shortNextBound (c e : Nat) (hc : 3 ≤ c) (he : 3 ≤ e) :
    14 ≤ 6 + c + e + (if c = 3 then 1 else 0) + (if e = 3 then 1 else 0) := by
  split <;> split <;> omega

theorem fewLeavesAtOrderSixteen (a b c d e f : Nat)
    (ha : 1 ≤ a) (hb : 1 ≤ b) (hc : 1 ≤ c) (hd : 1 ≤ d) (he : 1 ≤ e) (hf : 1 ≤ f)
    (hs : a + b + c + d + e + f = 10) :
    (if a = 1 then 1 else 0) + (if b = 1 then 1 else 0) +
      (if c = 1 then 1 else 0) + (if d = 1 then 1 else 0) +
      (if e = 1 then 1 else 0) + (if f = 1 then 1 else 0) ≥ (2 : Nat) := by
  split <;> split <;> split <;> split <;> split <;> split <;> omega

private def thirteenEndpoints (j : Nat) : Nat :=
  if j = 0 ∨ j = 12 then 1 else 0

private def thirteenFirstDeviation (i k : Nat) : List Nat :=
  (List.range 13).map fun j => thirteenEndpoints j +
    (if j = 2 * i + 1 then 1 else 0) + (if j = 2 * k then 1 else 0)

private def thirteenSecondDeviation (i k : Nat) : List Nat :=
  (List.range 13).map fun j => thirteenEndpoints j +
    (if j = 2 * i + 1 then 1 else 0) + (if j = 2 * k + 1 then 1 else 0)

private def thirteenBound (x : List Nat) : Bool :=
  let (w, a, b) := leading x
  decide (w = 8 ∧ a = 1 ∧ b ≤ 24)

set_option maxRecDepth 16384 in
theorem thirteenFirstDeviations :
    ((List.range 6).all fun i =>
      (List.range 7).all fun k => thirteenBound (thirteenFirstDeviation i k)) = true := by
  decide +kernel

set_option maxRecDepth 16384 in
theorem thirteenSecondDeviations :
    ((List.range 6).all fun i =>
      (List.range 6).all fun k => thirteenBound (thirteenSecondDeviation i k)) = true := by
  decide +kernel

#print axioms fourteenDeviations
#print axioms shortNextBound
#print axioms fewLeavesAtOrderSixteen
#print axioms thirteenFirstDeviations
#print axioms thirteenSecondDeviations

end SixFourteenSpineArithmetic
