import Std

set_option warningAsError true

namespace SixSpineHighHenselArithmetic

def matrixProduct (a b : List (List Int)) : List (List Int) :=
  a.map fun row => (List.range b.length).map fun j =>
    ((row.zipWith (· * ·) (b.map fun r => r[j]?.getD 0)).sum) % 13

def identity (n : Nat) : List (List Int) :=
  (List.range n).map fun i => (List.range n).map fun j => if i = j then 1 else 0

def gramMatrix : List (List Int) := [
  [2, 2, 2, 0, 0, 0, 0, 0, 0], [0, 4, 2, 0, 0, 0, 0, 0, 0],
  [9, 0, 6, 10, 1, 11, 3, 1, 9], [0, 0, 0, 4, 5, 8, 4, 5, 4],
  [0, 0, 0, 9, 3, 10, 0, 3, 5], [0, 0, 0, 7, 2, 1, 10, 10, 11],
  [0, 0, 0, 1, 4, 2, 8, 8, 3], [2, 2, 2, 4, 1, 1, 8, 6, 11], [0, 0, 0, 0, 0, 0, 0, 0, 4]]

def gramInverse : List (List Int) := [
  [10, 12, 4, 4, 9, 3, 4, 5, 6], [3, 6, 4, 4, 9, 3, 4, 5, 6],
  [7, 8, 5, 5, 8, 7, 5, 3, 1], [2, 0, 0, 3, 2, 7, 8, 11, 4],
  [6, 0, 0, 8, 2, 7, 3, 7, 4], [0, 0, 0, 2, 8, 10, 6, 0, 8],
  [12, 0, 0, 2, 4, 3, 9, 1, 11], [1, 0, 0, 11, 9, 8, 5, 12, 10],
  [0, 0, 0, 0, 0, 0, 0, 0, 10]]

def directMatrix : List (List Int) := [
  [1, 1, 1, 1, 1, 1], [0, 2, 1, 1, 2, 0], [8, 2, 0, 2, 8, 4],
  [1, 12, 2, 12, 1, 5], [3, 8, 10, 8, 2, 1], [8, 0, 0, 0, 8, 8]]

def directInverse : List (List Int) := [
  [8, 0, 7, 4, 1, 1], [4, 1, 6, 7, 2, 0], [12, 0, 1, 1, 0, 12],
  [11, 12, 6, 5, 11, 9], [4, 0, 10, 3, 12, 9], [1, 0, 9, 6, 0, 8]]

theorem gramFullRank : matrixProduct gramInverse gramMatrix = identity 9 := by decide

theorem directFullRank : matrixProduct directInverse directMatrix = identity 6 := by decide

def leafFactors (q : Int) : List Int :=
  [q + q^2 + q^3, 1 + q^2 + q^3, 1 + q + q^3, 1 + q + q^2]

theorem rootOne : (1 + 54^2 + 54^3 : Int) % 169 = 0 ∧
    (2 * 2 + 3 * 2^2 : Int) % 13 ≠ 0 ∧
    (leafFactors 54).map (fun n => n^12 % 169) = [118, 0, 131, 105] := by decide

theorem rootTwo : (1 + 72 + 72^3 : Int) % 169 = 0 ∧
    (1 + 3 * 7^2 : Int) % 13 ≠ 0 ∧
    (leafFactors 72).map (fun n => n^12 % 169) = [66, 92, 0, 79] := by decide

#print axioms gramFullRank
#print axioms directFullRank
#print axioms rootOne
#print axioms rootTwo

end SixSpineHighHenselArithmetic
