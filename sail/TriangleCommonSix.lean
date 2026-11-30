import Lean

namespace Sail.TriangleCommonSix

def bit (s i : Nat) : Bool := s / (2^i) % 2 == 1
def size (s : Nat) := ((List.range 3).filter (bit s)).length

-- The first outside vertex is blue to the three roots. At each root the
-- remaining two exterior points must pair with one another or both be blue.
def permitted (a b : Nat) : Bool :=
  (List.range 3).all (fun i => bit a i == bit b i) &&
  ((List.range 3).filter (fun i => bit a i && bit b i)).length ≤ 1

theorem residualTypes :
    ((List.range 64).filter (fun w => permitted (w/8) (w%8))) = [0,9,18,36] := by rfl

theorem graphMatching31 :
    ((List.range 4).filter (fun k => decide (6-k ≤ 4))) = [2,3] := by rfl

#print axioms residualTypes
#print axioms graphMatching31
end Sail.TriangleCommonSix
