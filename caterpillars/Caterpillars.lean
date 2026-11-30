import Lean

set_option warningAsError true

namespace Caterpillars

structure Colors where
  zero : Int
  one : Int
  two : Int

def ones : Colors := ⟨1, 1, 1⟩
def dot (v w : Colors) : Int := v.zero*w.zero + v.one*w.one + v.two*w.two
def mul (v w : Colors) : Colors := ⟨v.zero*w.zero, v.one*w.one, v.two*w.two⟩
def add (v w : Colors) : Colors := ⟨v.zero+w.zero, v.one+w.one, v.two+w.two⟩
def scale (k : Int) (v : Colors) : Colors := ⟨k*v.zero, k*v.one, k*v.two⟩
def adjacent (v : Colors) : Colors := ⟨v.one+v.two, v.zero+v.two, v.zero+v.one⟩

def weights (q : Int) (part : Nat) : Colors :=
  ⟨(q + q^2)^(part-1), q*(1+q^2)^(part-1), q^2*(1+q)^(part-1)⟩

def boundary (q : Int) : List Nat → Colors
  | [] => ones
  | a :: rest => adjacent (mul (weights q a) (boundary q rest))

/-- Sum over proper spine colorings, with the leaves summed into `weights`. -/
def ps3 (q : Int) : List Nat → Int
  | [] => 1
  | a :: rest => dot ones (mul (weights q a) (boundary q rest))

private theorem dot_move (x y z : Colors) :
    dot (adjacent (mul x y)) z = dot y (mul x (adjacent z)) := by
  simp [dot, adjacent, mul]
  grind

private theorem ps3_prefix (q : Int) (pre : List Nat) (a : Nat) (suffix : List Nat) :
    ps3 q (pre.reverse ++ a :: suffix) =
      dot (boundary q pre) (mul (weights q a) (boundary q suffix)) := by
  induction pre generalizing a suffix with
  | nil => rfl
  | cons b rest ih =>
    simp only [List.reverse_cons, List.append_assoc, List.singleton_append]
    rw [ih b (a :: suffix)]
    exact (dot_move (weights q b) (boundary q rest)
      (mul (weights q a) (boundary q suffix))).symm

private theorem boundary_symmetric (q : Int) (k : Nat) :
    (boundary q (List.replicate k 3)).zero = (boundary q (List.replicate k 3)).two := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp only [List.replicate_succ, boundary, adjacent, mul, weights] at *
    grind

private theorem adjacent_swap (a b u v : Colors)
    (hu : u.zero = u.two) (hv : v.zero = v.two)
    (h : (a.zero + a.two)*b.one = (b.zero + b.two)*a.one) :
    dot u (mul a (adjacent (mul b v))) = dot u (mul b (adjacent (mul a v))) := by
  have hExpand :
      dot u (mul a (adjacent (mul b v))) - dot u (mul b (adjacent (mul a v))) =
        (u.two*v.one-u.one*v.two) * ((a.zero+a.two)*b.one-(b.zero+b.two)*a.one) := by
    simp [dot, mul, adjacent, hu, hv]
    grind
  rw [h, Int.sub_self, Int.mul_zero] at hExpand
  omega

private def bridge (d v : Colors) : Colors := adjacent (mul d (adjacent (mul d (adjacent v))))

private theorem bridge_formula (d v : Colors) :
    bridge d v = add (scale (d.zero*d.one+d.zero*d.two+d.one*d.two) (adjacent v))
      (mul ⟨2*d.one*d.two, 2*d.zero*d.two, 2*d.zero*d.one⟩ v) := by
  cases d
  cases v
  simp [bridge, adjacent, mul, add, scale]
  grind

private theorem bridge_swap (a b d u v : Colors) (hu : u.zero = u.two) (hv : v.zero = v.two)
    (h : (a.zero+a.two)*b.one = (b.zero+b.two)*a.one) :
    dot u (mul a (bridge d (mul b v))) = dot u (mul b (bridge d (mul a v))) := by
  have hAdj := adjacent_swap a b u v hu hv h
  simp only [bridge_formula]
  have hExpand : ∀ x y k t z : Colors,
      dot z (mul x (add (scale (d.zero*d.one+d.zero*d.two+d.one*d.two) (adjacent (mul y t)))
        (mul k (mul y t)))) =
      (d.zero*d.one+d.zero*d.two+d.one*d.two)*dot z (mul x (adjacent (mul y t))) +
        dot z (mul x (mul k (mul y t))) := by
    intro x y k t z
    simp [dot, adjacent, mul, add, scale]
    grind
  rw [hExpand, hExpand, hAdj]
  simp [dot, mul]
  grind

private theorem weight_identity (q : Int) :
    ((weights q 5).zero+(weights q 5).two)*(weights q 4).one =
      ((weights q 4).zero+(weights q 4).two)*(weights q 5).one := by
  simp [weights]
  grind

/-- The central block is empty or consists of two copies of one part. -/
def middle : Option Nat → List Nat
  | none => []
  | some j => [j, j]

def types (l r : Nat) (mid : Option Nat) (a b : Nat) : List Nat :=
  List.replicate l 3 ++ a :: (middle mid ++ b :: List.replicate r 3)

theorem ps3_swap (q : Int) (l r : Nat) (mid : Option Nat) :
    ps3 q (types l r mid 5 4) = ps3 q (types l r mid 4 5) := by
  have hPrefix (a b : Nat) :
      ps3 q (types l r mid a b) = dot (boundary q (List.replicate l 3))
        (mul (weights q a) (boundary q (middle mid ++ b :: List.replicate r 3))) := by
    simpa only [types, List.reverse_replicate] using
      ps3_prefix q (List.replicate l 3) a (middle mid ++ b :: List.replicate r 3)
  rw [hPrefix, hPrefix]
  cases mid with
  | none =>
    exact adjacent_swap _ _ _ _ (boundary_symmetric q l) (boundary_symmetric q r) (weight_identity q)
  | some j =>
    exact bridge_swap _ _ (weights q j) _ _
      (boundary_symmetric q l) (boundary_symmetric q r) (weight_identity q)

/-- Signed difference of the two bipartition sizes, with first spine vertex positive. -/
def imbalance : List Nat → Int
  | [] => 0
  | a :: rest => 2 - (a : Int) - imbalance rest

private theorem imbalance_threes (r : Nat) (suffix : List Nat) :
    imbalance (List.replicate r 3 ++ suffix) =
      if r % 2 = 0 then imbalance suffix else -1 - imbalance suffix := by
  induction r with
  | zero => simp
  | succ r ih =>
    simp only [List.replicate_succ, List.cons_append, imbalance, ih]
    split <;> split <;> omega

private theorem imbalance_middle (mid : Option Nat) (a b : Nat) (xs : List Nat) :
    imbalance (a :: (middle mid ++ b :: xs)) = (b : Int) - a + imbalance xs := by
  cases mid <;> simp [middle, imbalance] <;> omega

theorem abs_imbalance_swap (l r : Nat) (mid : Option Nat) (h : l % 2 ≠ r % 2) :
    ((imbalance (types l r mid 5 4)).natAbs = 2 ∧ (imbalance (types l r mid 4 5)).natAbs = 0) ∨
    ((imbalance (types l r mid 5 4)).natAbs = 0 ∧ (imbalance (types l r mid 4 5)).natAbs = 2) := by
  have hTail : imbalance (List.replicate r 3) = (if r % 2 = 0 then 0 else -1) := by
    simpa [imbalance] using imbalance_threes r []
  simp only [types, imbalance_threes, imbalance_middle, hTail]
  split <;> split
  all_goals first | omega | decide

def twoSides : List Nat → Nat × Nat
  | [] => (0, 0)
  | a :: xs => let sides := twoSides xs; (1 + sides.2, a - 1 + sides.1)

def ps2 (q : Int) (xs : List Nat) : Int :=
  q^(twoSides xs).1 + q^(twoSides xs).2

private theorem twoSides_invariants (xs : List Nat) (h : ∀ a ∈ xs, 0 < a) :
    (twoSides xs).1 + (twoSides xs).2 = xs.sum ∧
      imbalance xs = ((twoSides xs).1 : Int) - (twoSides xs).2 := by
  induction xs with
  | nil => decide
  | cons a xs ih =>
    have ha := h a List.mem_cons_self
    have ht := ih (fun b hb => h b (List.mem_cons_of_mem _ hb))
    simp only [twoSides, imbalance, List.sum_cons]
    obtain ⟨hs, hi⟩ := ht
    constructor <;> omega

private theorem powers_separate (a b c d : Nat)
    (h2 : ((a : Int) - b).natAbs = 2) (h0 : ((c : Int) - d).natAbs = 0)
    (hSum : a + b = c + d) : (2 : Int)^a + 2^b ≠ 2^c + 2^d := by
  have core (k : Nat) : (2 : Int)^k + 2^(k+2) ≠ 2^(k+1) + 2^(k+1) := by
    have hp : 0 < (2 : Int)^k := Int.pow_pos (by decide : (0 : Int) < 2)
    simp [Int.pow_add]
    omega
  have hAB : b = a + 2 ∨ a = b + 2 := by omega
  rcases hAB with hab | hab
  · have hc : c = a + 1 := by omega
    have hd : d = a + 1 := by omega
    simpa only [hab, hc, hd] using core a
  · have hc : c = b + 1 := by omega
    have hd : d = b + 1 := by omega
    rw [Int.add_comm ((2 : Int)^a)]
    simpa only [hab, hc, hd] using core b

theorem ps2_swap_ne (l r : Nat) (mid : Option Nat) (h : l % 2 ≠ r % 2)
    (hMid : ∀ j, mid = some j → 0 < j) :
    ps2 2 (types l r mid 5 4) ≠ ps2 2 (types l r mid 4 5) := by
  have hValid (a b : Nat) (ha : 0 < a) (hb : 0 < b) : ∀ x ∈ types l r mid a b, 0 < x := by
    intro x hx
    cases mid with
    | none => simp [types, middle] at hx; grind
    | some j =>
      have hj := hMid j rfl
      simp [types, middle] at hx
      grind
  have hSums : (types l r mid 5 4).sum = (types l r mid 4 5).sum := by
    simp only [types, List.sum_append_nat, List.sum_cons]
    omega
  obtain ⟨hSumL, hSignL⟩ := twoSides_invariants _ (hValid 5 4 (by decide) (by decide))
  obtain ⟨hSumR, hSignR⟩ := twoSides_invariants _ (hValid 4 5 (by decide) (by decide))
  have hSum := hSumL.trans (hSums.trans hSumR.symm)
  rcases abs_imbalance_swap l r mid h with ⟨hL, hR⟩ | ⟨hL, hR⟩
  · exact powers_separate _ _ _ _ (hSignL ▸ hL) (hSignR ▸ hR) hSum
  · exact Ne.symm (powers_separate _ _ _ _ (hSignR ▸ hR) (hSignL ▸ hL) hSum.symm)

#print axioms ps3_swap
#print axioms ps2_swap_ne

end Caterpillars
