import Lean

namespace Sail.CliqueSeven

-- Two old pairs can join a free vertex in a blue block only if their union
-- covers all clique vertices that the free vertex sees in blue.
def pairs : List Nat :=
  ((List.range 7).bind fun i => ((List.range 7).filter fun j => i < j).map
    fun j => 2^i + 2^j)

def options (uncovered : Nat) : List (Nat × Nat) :=
  pairs.bind fun a => (pairs.filter fun b =>
    a < b && (((a ||| b) &&& uncovered) == uncovered)).map fun b => (a,b)

-- Relabel any three or four uncovered vertices as the first three or four.
-- For three, every option uses one of three distinguished pairs, at most once
-- each on blocks through the free vertex. For four there are just three options.
theorem coverThree : (options 7).all (fun ab =>
    [3,5,6].contains ab.1 || [3,5,6].contains ab.2) = true := by decide
theorem fourOptions : (options 15).length = 3 := by decide

theorem order33 (D heavy X inside : Int)
    (few : heavy ≤ 5) (incidences : 3*heavy ≤ D)
    (blueCount : 6*inside = 108 + 3*D - 2*X)
    (capacity : 2*inside ≤ 6*heavy + 20-D)
    (deviation : X+28-D ≤ 33) : False := by omega

#print axioms coverThree
#print axioms fourOptions
#print axioms order33
end Sail.CliqueSeven
