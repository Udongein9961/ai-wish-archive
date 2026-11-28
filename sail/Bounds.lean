import Lean

namespace Sail

/-- Integer elimination from the charge upper bound and the degree lower bound,
both cleared of denominators. The two incidence bounds are hypotheses. -/
theorem eliminate (n L D P : Int)
    (charge : 144*P ≤ 9*(n*(n-1)*(n-1)-D) +
      36*(n-7)*(8*L+2*n*(n-1)-D))
    (degrees : n*n*(n-1)*(n-1)-n*D ≤ 144*P) :
    n*(n-1)*(n*n-82*n+513)+(35*n-243)*D ≤ 288*(n-7)*L := by
  have h := Int.le_trans degrees charge
  clear charge degrees
  simp only [Int.mul_add, Int.add_mul, Int.mul_sub, Int.sub_mul, Int.mul_one,
    Int.one_mul, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm] at *
  simp only [← Int.mul_assoc] at *
  omega

#print axioms eliminate
end Sail
