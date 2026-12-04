import Lean

namespace Sail.Order37Balance

-- A,B,C are the first three absolute moment sums of the integer deviations;
-- X is their signed sum, T is the signed quadratic expression, k their support.
theorem twoBounds (A B C X T k : Int)
    (charge : 0 ≤ 324*A - 513*B - 36*C - 9*T + X*X)
    (signedSum : X*X ≤ A*A)
    (uncentered : -(A*A-B) ≤ T)
    (centered : 4*B - (37+A-2*k)*A + (B-A) ≤ T) :
    0 ≤ 324*A-522*B-36*C+10*(A*A) ∧
    0 ≤ (666-18*k)*A-558*B-36*C+10*(A*A) := by
  simp only [Int.sub_mul, Int.add_mul, Int.mul_assoc] at *
  omega

theorem noNonzeroDeviation (A B C k : Int) (apos : 0 < A)
    (ab : A ≤ B) (bc : B ≤ C) (kn : k ≤ 37) (cauchy : A*A ≤ k*B)
    (f0 : 0 ≤ 324*A-522*B-36*C+10*(A*A))
    (f1 : 0 ≤ (666-18*k)*A-558*B-36*C+10*(A*A)) : False := by
  by_cases small : k ≤ 23
  · have hkb := Int.mul_le_mul_of_nonneg_right small (show 0 ≤ B by omega)
    omega
  · have hcoef : 0 ≤ 594-10*k := by omega
    have hh := Int.mul_le_mul_of_nonneg_left ab hcoef
    have hk := Int.mul_le_mul_of_nonneg_right (show (24 : Int) ≤ k by omega)
      (show 0 ≤ A by omega)
    simp only [Int.sub_mul, Int.mul_assoc] at *
    omega

#print axioms twoBounds
#print axioms noNonzeroDeviation

theorem quantitativeRelease (A B C k slack : Int) (nonneg : 0 ≤ A)
    (ab : A ≤ B) (bc : B ≤ C) (kn : k ≤ 37) (cauchy : A*A ≤ k*B)
    (f0 : 0 ≤ 324*A-522*B-36*C+10*(A*A)+slack)
    (f1 : 0 ≤ (666-18*k)*A-558*B-36*C+10*(A*A)+slack) :
    64*A ≤ slack := by
  by_cases small : k ≤ 17
  · have hkb := Int.mul_le_mul_of_nonneg_right small (show 0 ≤ B by omega)
    omega
  · have hcoef : 0 ≤ 594-10*k := by omega
    have hh := Int.mul_le_mul_of_nonneg_left ab hcoef
    have hk := Int.mul_le_mul_of_nonneg_right (show (17 : Int) ≤ k by omega) nonneg
    simp only [Int.sub_mul, Int.mul_assoc] at *
    omega

#print axioms quantitativeRelease
end Sail.Order37Balance
