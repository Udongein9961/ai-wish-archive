import Std

namespace SevenMarkEnergy

/-- If nonzero residues with zero sum contain both signs, choose one of each.
Otherwise, there are at least three residues of the sole sign. -/
theorem leastExponentResidues (positive negative : Nat)
    (nonempty : 0 < positive + negative)
    (zero : ((positive : Int) - (negative : Int)) % 3 = 0) :
    (0 < positive ∧ 0 < negative) ∨ 3 ≤ positive ∨ 3 ≤ negative := by
  omega

/-- The signed representatives left after carrying occupy two residue classes. -/
theorem reducedCoefficientResidue (coefficient : Int)
    (nonzero : coefficient ≠ 0) (lower : -2 ≤ coefficient) (upper : coefficient ≤ 2) :
    coefficient % 3 = 1 ∨ coefficient % 3 = 2 := by
  omega

#print axioms leastExponentResidues
#print axioms reducedCoefficientResidue

end SevenMarkEnergy
