import Std

set_option warningAsError true

namespace SixSpineDegreeEightCrossArithmetic

theorem freePositiveColor (left right : Fin 4) :
    ∃ c : Fin 4, 0 < c.val ∧ c ≠ left ∧ c ≠ right := by
  revert left right
  decide +kernel

theorem recolorLowersPastMinimum (degree weight leaves color : Nat)
    (le : 5 ≤ leaves) (co : color ≤ 3) (part : leaves ≤ weight)
    (hw : weight ≤ degree + 1) :
    weight - leaves + color < degree := by omega

def positiveRunCost (n : Nat) : Nat := n + n/2

theorem mergePositiveRuns (a b : Nat) :
    positiveRunCost (a+b+1) ≤ positiveRunCost a + positiveRunCost b + 2 := by
  unfold positiveRunCost
  omega

theorem smallerCutoff (degree weight leaves increase : Nat)
    (le : 4 ≤ leaves) (hi : increase ≤ 2) (part : leaves ≤ weight)
    (hw : weight ≤ degree + 1) :
    weight - leaves + increase < degree := by omega

theorem parityKeepsPhase (base a b : Int) :
    (base + 6 * (a + 2*b)) % 12 = (base + 6*a) % 12 := by omega

theorem mod13Period :
    ∀ p : Fin 13, p.val ≠ 0 → p.val ^ 12 % 13 = 1 := by decide +kernel

def leafFactors (q : Nat) : List Nat :=
  (List.range 4).map fun i => ((List.range 4).filter (· != i)).foldl (fun sum j => sum + q^j) 0

def periodFromFive (modulus q : Nat) : Bool :=
  (leafFactors q).all fun f => f^11 % modulus == f^5 % modulus

theorem selectedPeriods :
    periodFromFive 9 2 && periodFromFive 16 7 && periodFromFive 49 44 := by decide +kernel

theorem orderSlopeBound (j n k slope step : Int) (hs : slope ≤ k) (ht : 0 ≤ step) :
    j + slope*step - k*(n + step) ≤ j - k*n := by
  have h := Int.mul_nonpos_of_nonpos_of_nonneg (show slope-k ≤ 0 by omega) ht
  grind

theorem binomialSecondDifference (r d : Int) :
    (r + 2*d)*(r + 2*d - 1) - 2*(r + d)*(r + d - 1) + r*(r - 1) =
    2*d*d := by grind

#print axioms freePositiveColor
#print axioms recolorLowersPastMinimum
#print axioms mergePositiveRuns
#print axioms smallerCutoff
#print axioms parityKeepsPhase
#print axioms mod13Period
#print axioms selectedPeriods
#print axioms orderSlopeBound
#print axioms binomialSecondDifference

end SixSpineDegreeEightCrossArithmetic
