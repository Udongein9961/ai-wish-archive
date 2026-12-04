import Std

namespace NegativeBaseDistance

theorem cancelNegativeBase (b : Int) (n : Nat) :
    b * (-b)^n + (-b)^(n+1) = 0 := by
  rw [Int.pow_succ]
  grind

theorem preserveDigitMass (b : Int) (n : Nat) :
    b * (-b)^n = (b - 1) * (-b)^(n+1) + (-b)^(n+2) := by
  rw [show n+2 = n+1+1 by omega, Int.pow_succ (-b) (n+1), Int.pow_succ (-b) n]
  grind

theorem placementCoefficientBounds (k : Int) (hk : 4 ≤ k) :
    3 * (k*k-4) < 4*k*k-5*k-6 ∧ 4*k*k-5*k-6 < 4 * (k*k-4) := by
  have h0 : 0 < (k-2)*(k-3) := Int.mul_pos (by omega) (by omega)
  have h1 : 0 < 5*k-10 := by omega
  grind

theorem placementModThree (k d i : Int) (hk : k % 3 = 1) :
    ((k*k-4)*d*(2*i-1) - (4*k*k-5*k-6)) % 3 = 1 := by
  obtain ⟨n, rfl⟩ : ∃ n : Int, k = 1 + 3*n := ⟨k/3, by omega⟩
  have h : ((1+3*n)*(1+3*n)-4)*d*(2*i-1) - (4*(1+3*n)*(1+3*n)-5*(1+3*n)-6) =
      7 + 3*((3*n*n+2*n-1)*d*(2*i-1)-3*n-12*n*n) := by grind
  rw [h]
  omega

#print axioms cancelNegativeBase
#print axioms preserveDigitMass
#print axioms placementCoefficientBounds
#print axioms placementModThree

end NegativeBaseDistance
