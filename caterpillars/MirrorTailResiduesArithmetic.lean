import Lean

set_option warningAsError true

namespace MirrorTailResiduesArithmetic

theorem forced_mirror_count (x y s : Int) (hy : 0 ≤ y) (hy' : y ≤ 2)
    (leading : (4*(x-y-s)) % 3 = 0) : y = (x-s) % 3 := by
  omega

theorem reversed_residue (T right : Int) (h : T % 4 = 0) :
    (T-right) % 4 = (-right) % 4 := by
  omega

theorem sum_difference_leading (u v s t : Int) :
    (u+v)*(u-v)-(s+t)*(s-t) = (u-s)*(u+s)-(v-t)*(v+t) := by
  grind

theorem scale_preserves_positive (n : Nat) (hn : 0 < n) (x : Nat) :
    0 < n*x ↔ 0 < x := by
  cases x with
  | zero => simp
  | succ k =>
    constructor
    · intro _
      omega
    · exact Nat.mul_pos hn

#print axioms forced_mirror_count
#print axioms reversed_residue
#print axioms sum_difference_leading
#print axioms scale_preserves_positive

end MirrorTailResiduesArithmetic
