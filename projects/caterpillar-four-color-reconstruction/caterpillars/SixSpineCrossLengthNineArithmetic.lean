import Std

set_option warningAsError true

namespace SixSpineCrossLengthNineArithmetic

theorem availablePositive (a b : Fin 4) :
    ∃ c : Fin 4, 1 ≤ c.val ∧ c ≠ a ∧ c ≠ b := by
  have h : ∀ i j : Fin 4, ∃ c : Fin 4, 1 ≤ c.val ∧ c ≠ i ∧ c ≠ j := by decide
  exact h a b

theorem recolorLowWord (leaves rest color : Nat)
    (hl : 5 ≤ leaves) (hc : color ≤ 3) (ht : leaves + rest ≤ 10) :
    color + rest ≤ 8 := by omega

theorem fifteenZeroCount (z : Nat) (hz : z ≤ 6) (hw : 15 ≤ z + 9) :
    z = 6 := by omega

theorem fifteenTwoWords (evenLeaves oddLeaves : Nat)
    (he : 8 + evenLeaves = 9) (ho : 7 + oddLeaves = 9) :
    15 + evenLeaves + oddLeaves = 18 := by omega

theorem allTwoAtOrderEighteen (a b c d e f : Nat)
    (ha : 2 ≤ a) (hb : 2 ≤ b) (hc : 2 ≤ c) (hd : 2 ≤ d)
    (he : 2 ≤ e) (hf : 2 ≤ f) (hs : 6 + a + b + c + d + e + f = 18) :
    a = 2 ∧ b = 2 ∧ c = 2 ∧ d = 2 ∧ e = 2 ∧ f = 2 := by omega

def twoMaskTable : List (Nat × Nat) :=
  [(0,2),(1,1),(2,2),(4,2),(8,2),(16,2),(32,1),
   (5,1),(10,2),(17,1),(18,2),(20,2),(34,1),(40,1),(21,1),(42,1)]

def nineCoefficient (m : Nat) : Nat :=
  (twoMaskTable.map fun (p,c) => if p &&& m = p then c else 0).sum

theorem maximumNineCoefficient :
    nineCoefficient 63 = 24 ∧
      ∀ m : Fin 64, m.val ≠ 63 → nineCoefficient m.val < 24 := by decide +kernel

theorem periodicFortyNine :
    ([42,48,18,21].all fun x => x^4 % 49 == x^10 % 49) = true := by decide +kernel

theorem mergePositiveCost (a b : Nat) :
    (a+b+1) + (a+b+1)/2 ≤ (a+a/2) + (b+b/2) + 2 := by omega

private abbrev Low := Nat × Nat × Nat
private def colors : List Nat := [0,1,2,3]

private def combine (xs : List Low) : Low :=
  let weight := ((xs.map Prod.fst).min?).getD 0
  let first := (xs.map fun (w,a,_) => if w = weight then a else 0).sum
  let next := (xs.map fun (w,a,b) => if w = weight then b
    else if w = weight + 1 then a else 0).sum
  (weight,first,next)

private def groupWeight (leaves color : Nat) : Nat :=
  if color = 0 then leaves else color

private def groupRaise (leaves color : Nat) : Nat :=
  if color = 1 then 0 else leaves

private def advance (xs : List Low) (leaves : Nat) : List Low :=
  colors.map fun c =>
    let (w,a,b) := combine ((colors.zip xs).filterMap fun (d,x) =>
      if c = d then none else some x)
    (w + groupWeight leaves c, a, b + a * groupRaise leaves c)

private def leading : List Nat → Low
  | [] => (0,1,0)
  | e :: tail => combine (tail.foldl advance
      (colors.map fun c => (groupWeight e c,1,groupRaise e c)))

def shortLowerBounds : List (Nat × Nat × Nat) :=
  [(2,4,24),(3,17,23),(4,30,22),(5,45,22),(6,50,22),(7,67,21),
   (8,74,21),(9,91,21),(10,96,20),(12,104,20),(13,125,20),(14,130,20),
   (16,142,19),(18,170,19),(20,180,19),(24,220,18)]

private def atBounds (leaves : List Nat) : Bool :=
  let (w,j,k) := leading leaves
  let n := leaves.sum + 6
  w == 9 && shortLowerBounds.any fun (r,b,m) => r == j && n+b ≤ k && m ≤ n

set_option maxRecDepth 65536 in
set_option maxHeartbeats 0 in
theorem shortBoundTable :
    let box := [2,3,4]
    (box.all fun a => box.all fun b => box.all fun c =>
      box.all fun d => box.all fun e => box.all fun f => atBounds [a,b,c,d,e,f]) = true := by
  decide +kernel

theorem fixedOrderLowTerms :
    leading [2,2,2,2,2,2] = (9,24,238) ∧
    leading [1,2,2,1,2,0,0,2] = (9,24,230) := by decide +kernel

#print axioms availablePositive
#print axioms recolorLowWord
#print axioms fifteenZeroCount
#print axioms fifteenTwoWords
#print axioms allTwoAtOrderEighteen
#print axioms maximumNineCoefficient
#print axioms periodicFortyNine
#print axioms mergePositiveCost
#print axioms shortBoundTable
#print axioms fixedOrderLowTerms

end SixSpineCrossLengthNineArithmetic
