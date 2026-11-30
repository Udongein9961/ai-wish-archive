import Lean

namespace Sail.BalancedNeighborhoods

/-- The normalized switch on an unordered pair of marked pairs i < j. -/
def switched (mask i j : Nat) : Bool :=
  if i == 0 then false else mask.testBit ((i-1)*(14-i)/2 + (j-i-1))

def edge (mask : Nat) (deleted : List (Nat × Nat)) (x y : Nat) : Bool :=
  if x / 2 == y / 2 then true
  else !(deleted.contains (x,y)) &&
    (if switched mask (x/2) (y/2) then x%2 != y%2 else x%2 == y%2)

def cliques (adj : Nat → Nat → Bool) : Nat → List Nat → Nat
  | 0, _ => 1
  | k+1, xs => (xs.map fun x => cliques adj k (xs.filter fun y => x < y && adj x y)).foldr Nat.add 0

def side₀ := edge 6549 [(0,8),(1,9),(4,14),(5,15),(6,14),(7,15),(10,12),(11,13)]
def side₁ := edge 6825 [(0,2),(1,9),(4,10),(5,11),(7,13),(8,14),(9,15),(12,14)]

set_option maxRecDepth 100000 in
set_option maxHeartbeats 10000000 in
theorem firstSide : cliques side₀ 4 (List.range 16) = 6 := by decide

set_option maxRecDepth 100000 in
set_option maxHeartbeats 10000000 in
theorem secondSide : cliques side₁ 4 (List.range 16) = 6 := by decide

theorem equalDeficits (d e : Nat) (total : d+e=16) (hd : d≤8) (he : e≤8) : d=8 ∧ e=8 := by omega

theorem incidenceObstruction (groups : Nat) : 33*6 ≠ 5*groups := by omega

def total {α : Type} (f : α → Nat) : List α → Nat
  | [] => 0
  | x :: xs => f x + total f xs

theorem totalZero {α : Type} (xs : List α) : total (fun _ => 0) xs = 0 := by
  induction xs with
  | nil => rfl
  | cons _ xs ih => simp [total, ih]

theorem totalAdd {α : Type} (f g : α → Nat) (xs : List α) :
    total (fun x => f x + g x) xs = total f xs + total g xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [total, ih, Nat.add_assoc, Nat.add_comm, Nat.add_left_comm]

theorem transposeSum {α β : Type} (f : α → β → Nat) (xs : List α) (ys : List β) :
    total (fun x => total (f x) ys) xs = total (fun y => total (fun x => f x y) xs) ys := by
  induction xs with
  | nil => exact (totalZero ys).symm
  | cons x xs ih =>
    change total (f x) ys + total (fun v => total (f v) ys) xs =
      total (fun y => f x y + total (fun v => f v y) xs) ys
    rw [ih]
    exact (totalAdd (f x) (fun y => total (fun v => f v y) xs) ys).symm

theorem uniformTotal {α : Type} (f : α → Nat) (xs : List α) (k : Nat) (h : ∀ x, f x = k) :
    total f xs = xs.length * k := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih => simp [total, h x, ih, Nat.succ_mul, Nat.add_comm]

/-- An incidence relation with the two computed valencies cannot exist. -/
theorem impossibleIncidence {α β : Type} (points : List α) (groups : List β)
    (incident : α → β → Nat) (size : points.length = 33)
    (pointCount : ∀ x, total (incident x) groups = 6)
    (groupCount : ∀ y, total (fun x => incident x y) points = 5) : False := by
  have eq := transposeSum incident points groups
  rw [uniformTotal _ points 6 pointCount, uniformTotal _ groups 5 groupCount, size] at eq
  omega

#print axioms firstSide
#print axioms secondSide
#print axioms equalDeficits
#print axioms incidenceObstruction
#print axioms impossibleIncidence
end Sail.BalancedNeighborhoods
