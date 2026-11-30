import Lean

set_option warningAsError true

namespace SevenHomometricArithmetic

def leftTemplate : List (Int × Int) :=
  [(0,0),(0,1),(0,5),(1,-6),(1,-5),(1,-3),(1,0)]

def rightTemplate : List (Int × Int) :=
  [(0,0),(0,1),(0,3),(0,6),(1,-5),(1,-4),(1,0)]

def distances : List (Int × Int) → List (Int × Int)
  | [] => []
  | x :: xs => xs.map (fun y => (y.1 - x.1, y.2 - x.2)) ++ distances xs

theorem symbolic_distances : (distances leftTemplate).Perm (distances rightTemplate) := by
  decide

theorem evaluated_distances (H : Int) :
    ((distances leftTemplate).map (fun (a,b) => a*H+b)).Perm
      ((distances rightTemplate).map (fun (a,b) => a*H+b)) :=
  symbolic_distances.map _

theorem cleared_derivative_factor (z : Int) :
    -(z+1)*(z^2-1)-(z-1)^2 = -z*(z-1)*(z+3) := by
  grind

theorem cleared_derivative_difference (k : Nat) :
    (-3 : Int)^k * (-((-3 : Int)+1)*((-3 : Int)^2-1)-((-3 : Int)-1)^2) = 0 := by
  rw [cleared_derivative_factor]
  simp

theorem unique_dominant_margin (H : Int) (hH : 13 ≤ H) :
    H-11 < H-9 ∧ 3 < H-9 ∧ 1 < H-9 ∧ -2*H+6 < -H-4 := by
  omega

#print axioms symbolic_distances
#print axioms evaluated_distances
#print axioms cleared_derivative_factor
#print axioms cleared_derivative_difference
#print axioms unique_dominant_margin

end SevenHomometricArithmetic
