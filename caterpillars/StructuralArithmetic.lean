import Lean

set_option warningAsError true

namespace StructuralArithmetic

def U (t : Int) : Int := t^2 + t
def V (t : Int) : Int := t^2 * (t + 2)

theorem principal_relation (t : Int) :
    V t ^ 2 - U t * V t - V t - U t ^ 3 + 2 * U t ^ 2 = 0 := by
  unfold U V
  grind

theorem distinct_leading_degrees (j j' h h' : Nat)
    (hj : j ≤ 2) (hj' : j' ≤ 2) (heq : 2*j + 3*h = 2*j' + 3*h') :
    j = j' ∧ h = h' := by
  omega

theorem cubic_derivative_numerator (q : Int) :
    (1 + 3*q^2) * (1 + q^2 + q^3) -
      (2*q + 3*q^2) * (1 + q + q^3) =
      (1 + q + q^2) * (q^2 - 3*q + 1) := by
  grind

/-- A higher power of the base cannot be absorbed by a coefficient coprime to 3. -/
theorem placement_exponents (a b : Int) (l r : Nat)
    (ha : a % 3 ≠ 0) (hb : b % 3 ≠ 0)
    (heq : a * (-3 : Int)^l = b * (-3 : Int)^r) :
    l = r ∧ a = b := by
  have hpow (n : Nat) : (-3 : Int)^n ≠ 0 :=
    Int.pow_ne_zero (by decide : (-3 : Int) ≠ 0)
  have cancel (a b : Int) (l r : Nat) (hlt : l < r)
      (h : a * (-3 : Int)^l = b * (-3 : Int)^r) : a % 3 = 0 := by
    obtain ⟨n, hn⟩ := Nat.exists_eq_add_of_lt hlt
    rw [hn, Int.pow_succ, Int.pow_add] at h
    have hmul : (-3 : Int)^l * a = (-3 : Int)^l * ((-3) * (b * (-3 : Int)^n)) := by
      calc
        _ = a * (-3 : Int)^l := Int.mul_comm ..
        _ = _ := h
        _ = _ := by ac_rfl
    have ha' := Int.eq_of_mul_eq_mul_left (hpow l) hmul
    rw [ha']
    simp [Int.mul_emod]
  have hsame : l = r := by
    rcases Nat.lt_trichotomy l r with hl | hm | hr
    · exact False.elim (ha (cancel a b l r hl heq))
    · exact hm
    · exact False.elim (hb (cancel b a r l hr heq.symm))
  refine ⟨hsame, ?_⟩
  rw [hsame] at heq
  exact Int.eq_of_mul_eq_mul_left (hpow r) (by simpa [Int.mul_comm] using heq)

theorem placement_leading_coefficient (d i : Int) :
    (6*d*(2*i-1)-19) % 3 = 2 := by
  rw [Int.sub_emod, Int.mul_emod, Int.mul_emod 6 d]
  simp

#print axioms principal_relation
#print axioms distinct_leading_degrees
#print axioms cubic_derivative_numerator
#print axioms placement_exponents
#print axioms placement_leading_coefficient

end StructuralArithmetic
