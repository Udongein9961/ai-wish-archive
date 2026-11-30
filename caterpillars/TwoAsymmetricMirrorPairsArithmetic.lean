import Lean

set_option warningAsError true

namespace TwoAsymmetricMirrorPairsArithmetic

def category (n : Nat) : Int × Int × Int :=
  if n % 2 = 1 then (1, 0, 0) else if n % 4 = 0 then (0, 1, 0) else (0, 0, 1)

def add (a b : Int × Int × Int) : Int × Int × Int :=
  (a.1+b.1, a.2.1+b.2.1, a.2.2+b.2.2)

def sub (a b : Int × Int × Int) : Int × Int × Int :=
  (a.1-b.1, a.2.1-b.2.1, a.2.2-b.2.2)

theorem band_profile : ∀ q : Fin 4,
    sub (add (category (q.val+2)) (category q.val))
        (add (category (q.val+1)) (category (q.val+1))) =
      (match q.val with
       | 1 => (2, 0, -2)
       | 3 => (2, -2, 0)
       | _ => (-2, 1, 1)) := by
  decide

theorem tail_cannot_cancel (d e : Int) (tail : Nat)
    (dominates : tail < d.natAbs) (bounded : e.natAbs ≤ tail) : d+e ≠ 0 := by
  intro h
  have he : d = -e := by omega
  rw [he, Int.natAbs_neg] at dominates
  omega

#print axioms band_profile
#print axioms tail_cannot_cancel

end TwoAsymmetricMirrorPairsArithmetic
