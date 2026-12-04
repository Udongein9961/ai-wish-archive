import Lean

namespace Sail

-- D, A, C are sums of the second, first absolute and third absolute moments.
def MomentBound (n D A C : Int) : Prop :=
  n*(n-1)*((n-9)*(n-37)) + 8*(n-18)*D + 9*C ≤ 36*(n-1)*A

theorem moments_of_counts (n D A C E : Int)
    (degrees : (n-9)*(n*(n-1)*(n-1)-D) ≤ 36*E)
    (charge : 4*E ≤ (n-9)*(4*n*(n-1)-2*D)+4*(n-1)*A+(n-1)*D-C) :
    MomentBound n D A C := by
  unfold MomentBound
  simp only [Int.mul_sub, Int.sub_mul, Int.mul_add, Int.add_mul, Int.mul_one,
    Int.one_mul, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm] at *
  simp only [← Int.mul_assoc] at *
  omega

theorem exclude39 (D A C : Int) (hd : 0 ≤ D)
    (h : MomentBound 39 D A C) (absBound : 8*A ≤ D+39*12)
    (cubeBound : 2*D ≤ C) : False := by
  unfold MomentBound at h
  omega

theorem excludeLarge (n D A C : Int) (hn : 40 ≤ n) (hd : 0 ≤ D) (hc : 0 ≤ C)
    (h : MomentBound n D A C) (cauchy : A*A ≤ n*D) : False := by
  have hp : 0 ≤ n-1 := by omega
  have hnp : 0 ≤ n*(n-1) := Int.mul_nonneg (by omega) hp
  have h93 : (93 : Int) ≤ (n-9)*(n-37) := by
    have ha := Int.mul_le_mul_of_nonneg_right (show (31:Int) ≤ n-9 by omega)
      (show 0 ≤ n-37 by omega)
    omega
  have hfirst := Int.mul_le_mul_of_nonneg_left h93 hnp
  have hfour := Int.mul_le_mul_of_nonneg_right
    (show 4*(n-1) ≤ 8*(n-18) by omega) hd
  have hprod : (n-1)*(93*n+4*D) ≤ (n-1)*(36*A) := by
    unfold MomentBound at h
    calc
      _ = n*(n-1)*93 + 4*(n-1)*D := by rw [Int.mul_add]; ac_rfl
      _ ≤ 36*(n-1)*A := by omega
      _ = _ := by ac_rfl
  have hbase : 93*n+4*D ≤ 36*A := by
    apply Classical.byContradiction
    intro ht
    have hh := Int.mul_lt_mul_of_pos_left (show 36*A < 93*n+4*D by omega)
      (show 0 < n-1 by omega)
    omega
  have hfinal := Int.mul_le_mul_of_nonneg_left hbase (show 0 ≤ n by omega)
  have hsq : 0 ≤ (2*A-9*n)*(2*A-9*n) := by
    by_cases ht : 0 ≤ 2*A-9*n
    · exact Int.mul_nonneg ht ht
    · have hz := Int.mul_nonneg (show 0 ≤ -(2*A-9*n) by omega)
          (show 0 ≤ -(2*A-9*n) by omega)
      simpa only [Int.neg_mul_neg] using hz
  have hpos := Int.mul_pos (show 0<n by omega) (show 0<n by omega)
  simp only [Int.mul_sub, Int.sub_mul, Int.mul_add, Int.add_mul, Int.mul_assoc,
    Int.mul_left_comm, Int.mul_comm] at hsq hfinal
  simp only [← Int.mul_assoc] at hsq hfinal
  omega

#print axioms moments_of_counts
#print axioms exclude39
#print axioms excludeLarge
end Sail
