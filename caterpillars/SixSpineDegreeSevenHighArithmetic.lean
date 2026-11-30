import Lean

set_option warningAsError true

namespace SixSpineDegreeSevenHighArithmetic

def words : Nat → List (List Nat)
  | 0 => [[]]
  | n + 1 => (words n).flatMap fun tail =>
    ((List.range 4).filter fun c => tail.head? != some c).map (fun c => c :: tail)

def zeroMask : List Nat → Nat
  | [] => 0
  | c :: tail => (if c = 0 then 1 else 0) + 2 * zeroMask tail

def cheapWords (limit : Nat) : List (Nat × Nat) :=
  ((words 6).filter fun w => w.sum ≤ limit).map fun w => (zeroMask w, w.sum)

def countedMasks (limit : Nat) : List (Nat × Nat × Nat) :=
  (List.range 64).filterMap fun mask =>
    let costs := ((cheapWords limit).filter fun row => row.1 = mask).map Prod.snd
    if costs.isEmpty then none
    else
      let least := costs.foldl min (limit + 1)
      some (mask, least, (costs.filter (· = least)).length)

def maskTable : List (Nat × Nat × Nat) :=
  [(1,7,1),(2,7,2),(4,7,2),(5,5,1),(8,7,2),(9,6,4),(10,5,2),(16,7,2),
   (17,5,1),(18,5,2),(20,5,2),(21,3,1),(32,7,1),(33,6,2),(34,5,1),
   (36,6,4),(37,4,2),(40,5,1),(41,4,2),(42,3,1)]

set_option maxRecDepth 16384 in
theorem minimum_zero_mask_table : countedMasks 7 = maskTable := by decide +kernel

set_option maxRecDepth 16384 in
theorem complete_minimum_zero_mask_table :
    countedMasks 9 = (0,9,2) :: maskTable := by decide +kernel

def maskWeight (leaves : List Nat) (mask : Nat) : Nat :=
  (leaves.zipIdx.map fun (x,i) => if mask.testBit i then x else 0).sum

def cap (leaves : List Nat) : Bool :=
  let weights := maskTable.map fun (mask,weight,copies) =>
    (maskWeight leaves mask+weight,copies)
  weights.any (fun pair => pair.1 < 7) ||
    ((weights.filter fun pair => pair.1 = 7).map Prod.snd).sum ≤ 14

def atEnds (a f : Nat) : Bool :=
  (List.range 5).all fun b => (List.range 5).all fun c =>
    (List.range 5).all fun d => (List.range 5).all fun e => cap [a,b,c,d,e,f]

set_option maxRecDepth 65536 in
set_option maxHeartbeats 0 in
theorem first_coefficient_bound :
    [1,2,3,4].all (fun a => [1,2,3,4].all (atEnds a)) = true := by decide +kernel

def leafPeriod (modulus : Nat) : Bool :=
  (List.range modulus).all fun x => x^5 % modulus == 0 || x^12 % modulus == 1

theorem finite_periods : ([7,9,13,16].all leafPeriod) = true := by decide +kernel

theorem minimum_with_large_slot (e w : Nat) (he : e ≥ 6) (hw : w ≥ 3)
    (h : e+w ≤ 9) : e = 6 ∧ w = 3 := by omega

theorem cubic_homogeneous_cancellation (a b x : Int) :
    (a+x)^3 - (b+x)^3 =
      (a^3-b^3) + 3*(a*a-b*b)*x + 3*(a-b)*x*x := by grind

#print axioms minimum_zero_mask_table
#print axioms complete_minimum_zero_mask_table
#print axioms first_coefficient_bound
#print axioms finite_periods
#print axioms minimum_with_large_slot
#print axioms cubic_homogeneous_cancellation

end SixSpineDegreeSevenHighArithmetic
