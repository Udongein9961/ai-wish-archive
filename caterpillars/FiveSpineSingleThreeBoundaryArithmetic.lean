import Lean

set_option warningAsError true

namespace FiveSpineSingleThreeBoundaryArithmetic

theorem center_correction (X Y Z D k m : Int)
    (hV : 40 * X + 36 * Y - 24 * Z = 0)
    (hQ : D = 5 * X + 3 * Y - 6 * Z)
    (hJ : D + k + 2 * m = 0)
    (hk : -1 ≤ k ∧ k ≤ 1) (hm : -1 ≤ m ∧ m ≤ 1)
    (hinc : k = 1 → m = 1 → X ≥ 1 ∧ Y ≥ 1)
    (hdec : k = -1 → m = -1 → X ≤ -1 ∧ Y ≤ -1) :
    D = 0 := by
  have hX : X % 3 = 0 := by omega
  have hD : D = -5 * X - 6 * Y := by omega
  have hmod : D % 3 = 0 := by omega
  by_cases hpos : D > 0
  · have h := hdec (by omega) (by omega)
    omega
  · by_cases hneg : D < 0
    · have h := hinc (by omega) (by omega)
      omega
    · omega

theorem even_parameters (x x' y : Int) (hV : 5 * (x+x') = 3*y)
    (hParity : x % 2 = x' % 2) (hy : y < 0) :
    ∃ n : Int, n ≥ 1 ∧ y = -10*n := by
  refine ⟨-(y/10), ?_, ?_⟩ <;> omega

theorem endpoint_five_case (k c n : Int) (hk : k ≥ 1)
    (he : k*(1-c+15*n) = 2) :
    (k = 1 ∧ c = 15*n-1) ∨ (k = 2 ∧ c = 15*n) := by
  let u := 1-c+15*n
  have he' : k*u = 2 := he
  have hu : u ≥ 1 := by
    by_cases hp : u ≥ 1
    · exact hp
    · have hn : k*u ≤ 0 := Int.mul_nonpos_of_nonneg_of_nonpos (by omega) (by omega)
      omega
  have hle : k ≤ 2 := by
    have hb : 1*k ≤ u*k := Int.mul_le_mul_of_nonneg_right hu (by omega)
    rw [Int.mul_comm u k, he'] at hb
    omega
  have hcases : k = 1 ∨ k = 2 := by omega
  rcases hcases with h | h <;> simp [h, u] at he' <;> omega

theorem phase_swap_gap (k c n : Int) (hn : n ≥ 1)
    (hcase : (k = 1 ∧ c = 15*n-1) ∨ (k = 2 ∧ c = 15*n))
    (hswap : (3-c+7*n) % 6 = 0) :
    k = 1 ∧ n % 3 = 2 ∧ 36 * (8*n-4) ≥ 432 := by
  rcases hcase with h | h <;> omega

theorem endpoint_center_candidates (c c' E E' h h' : Int)
    (hc : 4 ≤ c ∧ c < c') (hE : 0 ≤ E ∧ E ≤ E' ∧ E' ≤ 1)
    (hH : -1 ≤ h-h' ∧ h-h' ≤ 1) (hgap : E = 1 → c' ≤ c)
    (hF : c+h+2*E+4*(if c = 4 then 1 else 0) = c'+h'+2*E') :
    (c = 4 ∧ 5 ≤ c' ∧ c' ≤ 9) ∨
      (c ≥ 5 ∧ c' = c+1 ∧ E = 0 ∧ E' = 0 ∧ h-h' = 1) := by
  have hzero : E = 0 := by
    by_cases hp : E = 1
    · have hb := hgap hp
      omega
    · omega
  split at hF <;> omega

theorem even_center_candidates (c c' E E' : Int)
    (hc : 4 ≤ c ∧ c < c') (hE : 0 ≤ E ∧ E ≤ 1 ∧ 0 ≤ E' ∧ E' ≤ 2)
    (hF : c+2*E+4*(if c = 4 then 1 else 0) = c'+2*E') :
    (c = 4 ∧ (c' = 6 ∨ c' = 8 ∨ c' = 10)) ∨
      (c ≥ 5 ∧ c' = c+2 ∧ E = 1 ∧ E' = 0) := by
  split at hF <;> omega

#print axioms center_correction
#print axioms even_parameters
#print axioms endpoint_five_case
#print axioms phase_swap_gap
#print axioms endpoint_center_candidates
#print axioms even_center_candidates

end FiveSpineSingleThreeBoundaryArithmetic
