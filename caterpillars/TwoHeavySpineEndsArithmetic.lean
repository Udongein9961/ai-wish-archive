import Lean

set_option warningAsError true

namespace TwoHeavySpineEndsArithmetic

theorem circuit_budget (cap outside d gap : Nat)
    (hg : 93*cap + 3817 ≤ gap) (ho : outside ≤ 93*cap + 96) (hd : d ≤ 465) :
    outside + 8*d < gap := by
  omega

def allocation (heavy light : Int) (heavyColor lightColor : Bool) : Int :=
  (if heavyColor then heavy else 0) + (if lightColor then light else 0)

theorem allocation_spacing (heavy light gap : Int)
    (hl : gap ≤ light) (hh : gap ≤ heavy - light)
    (x y x' y' : Bool) (h : (x, y) ≠ (x', y')) :
    gap ≤ allocation heavy light x y - allocation heavy light x' y' ∨
      gap ≤ allocation heavy light x' y' - allocation heavy light x y := by
  cases x <;> cases y <;> cases x' <;> cases y' <;> simp_all [allocation] <;> omega

theorem color_three_allocation_bound (cap dF dq : Int)
    (hFl : -(3*cap + 6) ≤ 2*dF) (hFu : 2*dF ≤ 3*cap + 6)
    (hql : -(3*cap + 6) ≤ dq) (hqu : dq ≤ 3*cap + 6) :
    -(3*(3*cap + 6)) ≤ 2*(dF - dq) ∧ 2*(dF - dq) ≤ 3*(3*cap + 6) := by
  omega

theorem matched_support (cap light allocation : Int)
    (hc : 0 ≤ cap) (hl : 93*cap + 3817 ≤ light) (ha : light ≤ allocation) :
    3*(3*cap + 6) < 2*allocation := by
  omega

theorem crossed_match_impossible (cap e f e' f' : Int) (hc : 0 ≤ cap)
    (h : 93*cap + 3817 ≤ e - f) (h' : 93*cap + 3817 ≤ e' - f')
    (hcross : 2*(e - f') ≤ 3*(3*cap + 6))
    (hcross' : 2*(e' - f) ≤ 3*(3*cap + 6)) : False := by
  omega

inductive Color where
  | zero | one | two | three

def mask (entries : Color → Int) (forbidden : Color) : Int :=
  entries .zero + entries .one + entries .two + entries .three - entries forbidden

theorem mask_injective (a b : Color → Int) (h : mask a = mask b) : a = b := by
  have h0 := congrFun h Color.zero
  have h1 := congrFun h Color.one
  have h2 := congrFun h Color.two
  have h3 := congrFun h Color.three
  simp only [mask] at h0 h1 h2 h3
  funext color
  cases color <;> omega

def maskBoth (entries : Color → Color → Int) (first last : Color) : Int :=
  mask (fun i => mask (entries i) last) first

theorem maskBoth_injective (a b : Color → Color → Int) (h : maskBoth a = maskBoth b) : a = b := by
  have hr (j : Color) : (fun i => mask (a i) j) = (fun i => mask (b i) j) := by
    apply mask_injective
    funext i
    exact congrFun (congrFun h i) j
  funext i
  apply mask_injective
  funext j
  exact congrFun (hr j) i

def walkEntries : Nat → Int × Int
  | 0 => (1, 0)
  | steps + 1 =>
    let (diagonal, offDiagonal) := walkEntries steps
    (3 * offDiagonal, diagonal + 2 * offDiagonal)

theorem walk_diagonal_difference (steps : Nat) :
    (walkEntries steps).1 - (walkEntries steps).2 = (-1 : Int) ^ steps := by
  induction steps with
  | zero => rfl
  | succ steps prior =>
      simp only [walkEntries, Int.pow_succ]
      omega

#print axioms circuit_budget
#print axioms allocation_spacing
#print axioms color_three_allocation_bound
#print axioms matched_support
#print axioms crossed_match_impossible
#print axioms maskBoth_injective
#print axioms walk_diagonal_difference

end TwoHeavySpineEndsArithmetic
