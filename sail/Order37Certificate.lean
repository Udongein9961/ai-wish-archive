import Lean

namespace Sail.Order37Certificate

-- Each pair is (integer column weight, nonnegative multiplicity).
def mass : List (Int × Nat) → Nat
  | [] => 0
  | (_,n)::xs => n + mass xs

def value : List (Int × Nat) → Int
  | [] => 0
  | (w,n)::xs => w*(n:Int) + value xs

theorem sumBound (xs : List (Int × Nat)) (upper : Int)
    (h : ∀ p ∈ xs, p.1 ≤ upper) : value xs ≤ upper*(mass xs : Int) := by
  induction xs with
  | nil => simp [value, mass]
  | cons p xs ih =>
    rcases p with ⟨w,n⟩
    have hw : w ≤ upper := h (w,n) (by simp)
    have ht := ih (fun p hp => h p (by simp [hp]))
    have hm := Int.mul_le_mul_of_nonneg_right hw (Int.ofNat_zero_le n)
    simp [value, mass, Int.ofNat_add, Int.mul_add] at *
    omega

theorem impossible (xs : List (Int × Nat)) (roots : Nat) (pos : 0 < roots)
    (total : mass xs = 336*roots) (exact : value xs = 1000000000*(roots:Int))
    (cap : ∀ p ∈ xs, p.1 ≤ 140) : False := by
  have h := sumBound xs 140 cap
  rw [total,exact] at h
  omega

#print axioms sumBound
#print axioms impossible
end Sail.Order37Certificate
