import Lean

set_option warningAsError true

namespace SixSpineDegreeSixArithmetic

def words : Nat → List (List Nat)
  | 0 => [[]]
  | n + 1 => (words n).flatMap fun tail =>
    ((List.range 4).filter fun c => tail.head? != some c).map (fun c => c :: tail)

def zeroMask : List Nat → Nat
  | [] => 0
  | c :: tail => (if c = 0 then 1 else 0) + 2 * zeroMask tail

def cheapWords : List (Nat × Nat) :=
  ((words 6).filter fun w => w.sum ≤ 6).map fun w => (zeroMask w, w.sum)

def countedMasks : List (Nat × Nat × Nat) :=
  (List.range 64).filterMap fun mask =>
    let costs := (cheapWords.filter fun row => row.1 = mask).map Prod.snd
    if costs.isEmpty then none
    else
      let least := costs.foldl min 7
      some (mask, least, (costs.filter (· = least)).length)

def maskTable : List (Nat × Nat × Nat) :=
  [(5,5,1),(9,6,4),(10,5,2),(17,5,1),(18,5,2),(20,5,2),
   (21,3,1),(33,6,2),(34,5,1),(36,6,4),(37,4,2),(40,5,1),(41,4,2),(42,3,1)]

set_option maxRecDepth 16384 in
theorem minimum_zero_mask_table : countedMasks = maskTable := by decide +kernel

def maskWeight (leaves : List Nat) (mask : Nat) : Nat :=
  (leaves.zipIdx.map fun (x, i) => if mask.testBit i then x else 0).sum

def cap (leaves : List Nat) : Bool :=
  let weights := maskTable.map fun (mask, weight, copies) =>
    (maskWeight leaves mask + weight, copies)
  weights.any (fun pair => pair.1 < 6) ||
    ((weights.filter fun pair => pair.1 = 6).map Prod.snd).sum ≤ 8

def atEnds (a f : Nat) : Bool :=
  (List.range 5).all fun b => (List.range 5).all fun c =>
    (List.range 5).all fun d => (List.range 5).all fun e => cap [a,b,c,d,e,f]

set_option maxRecDepth 65536 in
set_option maxHeartbeats 0 in
theorem first_coefficient_bound :
    [1,2,3,4].all (fun a => [1,2,3,4].all (atEnds a)) = true := by decide +kernel

theorem noncontributing_large_position (e w : Nat) (he : e ≥ 6) (hw : w ≥ 3) :
    e+w > 8 := by omega

theorem quadratic_period (x : Int) :
    (x+12)*(x+11)-x*(x-1) = 12*(2*x+11) := by grind

theorem distance_period (sum diagonal : Int) :
    (24*sum+144*diagonal)%24=0 := by omega

#print axioms minimum_zero_mask_table
#print axioms first_coefficient_bound
#print axioms noncontributing_large_position
#print axioms quadratic_period
#print axioms distance_period

end SixSpineDegreeSixArithmetic
