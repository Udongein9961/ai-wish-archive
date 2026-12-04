import Lean

namespace Sail.Quotient

def digit (v i : Nat) := v / 3^i % 3

def blue (a b c : Nat) : Bool :=
  let w := (if a = 0 then 0 else 1) + (if b = 0 then 0 else 1) +
    (if c = 0 then 0 else 1)
  w == 0 || w == 2

def color (v : Nat) := blue (digit v 0) (digit v 1) (digit v 2)
def mix (v w t : Nat) :=
  let coord := fun i => (digit v i + t * digit w i) % 3
  blue (coord 0) (coord 1) (coord 2)

def mono (v w : Nat) : Bool := color v == color w &&
  color v == mix v w 1 && color v == mix v w 2

set_option maxRecDepth 100000 in
set_option maxHeartbeats 6000000 in
theorem finite_pair_count :
    (List.range 27).foldl (fun s v => s + ((List.range 27).filter (mono v)).length) 0 = 49 := by
  rfl

#print axioms finite_pair_count
end Sail.Quotient
