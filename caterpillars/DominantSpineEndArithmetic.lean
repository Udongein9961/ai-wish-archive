import Lean

set_option warningAsError true

namespace DominantSpineEndArithmetic

/-- The fixed-factor degree budget, after omitting a color of cubic degree. -/
theorem four_color_budget (n e outside d : Nat)
    (he : 3*n + 10 ≤ e) (ho : outside ≤ 9*n + 5) (hd : d ≤ 3) :
    outside + 8*d < 3*e := by
  omega

/-- The fixed-factor degree budget, after omitting the middle color. -/
theorem three_color_budget (n e outside d : Nat)
    (he : 2*n + 3 ≤ e) (ho : outside ≤ 4*n + 2) (hd : d ≤ 1) :
    outside + 3*d < 2*e := by
  omega

theorem comparison_degree (n n' delta degree color : Nat)
    (hn : n' + delta = n) (hdegree : degree ≤ 3) :
    color + degree * delta + 3*n' ≤ 3*n + color := by
  have hm : degree * delta ≤ 3 * delta :=
    Nat.mul_le_mul_right delta hdegree
  omega

/-- Only one positive shift fits inside the two-unit change at the root. -/
theorem ambiguous_shift (m ord ord' delta : Nat)
    (hdelta : 0 < delta)
    (hout : m < ord) (hout' : m < ord')
    (hbound : ord ≤ m + 2) (hbound' : ord' ≤ m + 2)
    (hord : ord = ord' + delta) :
    delta = 1 ∧ ord = m + 2 ∧ ord' = m + 1 := by
  omega

/-- The first coefficient violating the proposed larger root weight is positive. -/
theorem positive_jet (pinned root : Int) (hp : 0 ≤ pinned) (hr : 0 < root) :
    pinned + root ≠ 0 := by
  omega

theorem copies_divide_shift (copies order order' shift : Int)
    (h : copies*order = shift + copies*order') : copies ∣ shift := by
  refine ⟨order - order', ?_⟩
  grind

#print axioms four_color_budget
#print axioms three_color_budget
#print axioms comparison_degree
#print axioms ambiguous_shift
#print axioms positive_jet
#print axioms copies_divide_shift

end DominantSpineEndArithmetic
