import Lean

set_option warningAsError true

namespace FourEvenPartsArithmetic

theorem quotient_bound_six (a b c m : Int)
    (ha : -m ≤ a ∧ a ≤ m) (hb : b = m ∨ b = -m) (hc : -m ≤ c ∧ c ≤ m)
    (h : -6 ≤ 3*a + 10*b + 3*c ∧ 3*a + 10*b + 3*c ≤ 6) : m ≤ 1 := by
  rcases hb with hb | hb <;> omega

theorem impossible_exception (a h : Int) (ha : a % 4 = 0) (hh : h % 4 = 0) :
    3*h ≠ 2*(a-1) := by
  omega

structure Gaussian where
  re : Int
  im : Int

def add (x y : Gaussian) : Gaussian := ⟨x.re + y.re, x.im + y.im⟩
def mul (x y : Gaussian) : Gaussian := ⟨x.re*y.re - x.im*y.im, x.re*y.im + x.im*y.re⟩

def centered0 (a : Int) : Gaussian := ⟨a-4, 4*(a-1)⟩
def centered1 (a : Int) : Gaussian := ⟨3*a-4, -4*(a-1)⟩
def centered2 (a : Int) : Gaussian := ⟨4-3*a, -4*(a-1)⟩
def centered3 (a : Int) : Gaussian := ⟨4-a, 4*(a-1)⟩

def tripleSum (a b c : Int) : Gaussian :=
  add (add (mul (mul (centered0 a) (centered0 b)) (centered0 c))
           (mul (mul (centered1 a) (centered1 b)) (centered1 c)))
      (add (mul (mul (centered2 a) (centered2 b)) (centered2 c))
           (mul (mul (centered3 a) (centered3 b)) (centered3 c)))

/-- Scales the four-color mean by 32, since the local derivatives were doubled. -/
theorem cubic_color_moment (a b c : Int) :
    (tripleSum a b c).re = 0 ∧
    (tripleSum a b c).im = 64*((a-1) + (b-1) + (c-1) - 3*(a-1)*(b-1)*(c-1)) := by
  simp only [tripleSum, centered0, centered1, centered2, centered3, add, mul]
  grind

abbrev Eisenstein := Int × Int

def eisensteinAdd (u v : Eisenstein) : Eisenstein := (u.1 + v.1, u.2 + v.2)
def eisensteinMul (u v : Eisenstein) : Eisenstein :=
  (u.1*v.1 - u.2*v.2, u.1*v.2 + u.2*v.1 - u.2*v.2)

def defectRatio (r a : Nat) : Eisenstein :=
  match (2 + r*a) % 3 with
  | 0 => (-1, 0)
  | 1 => (0, -1)
  | _ => (1, 1)

def alternatingProducts (r : Nat) : List Nat → Eisenstein × Eisenstein
  | [] => ((1, 0), (1, 0))
  | a :: as =>
    let (u, v) := alternatingProducts r as
    (eisensteinMul (defectRatio r a) v, u)

def alternatingSum (r : Nat) : List Nat → Eisenstein
  | [] => (1, 0)
  | as@(_ :: _) =>
    let (u, v) := alternatingProducts r as
    eisensteinAdd u v

def defectCoefficient (r : Nat) (left : List Nat) : List Nat → Eisenstein
  | [] => (0, 0)
  | a :: right =>
    let next := defectCoefficient r (left ++ [a]) right
    if a = 0 then
      eisensteinAdd (eisensteinMul (alternatingSum r left) (alternatingSum r right)) next
    else next

def boundaryCoefficientDifference (r : Nat) : Eisenstein :=
  let a := defectCoefficient r [] [0,2,3,1,1,0,1,0,3,3]
  let b := defectCoefficient r [] [0,2,0,0,1,0,2,3,3,3]
  (a.1 - b.1, a.2 - b.2)

theorem cyclotomic_table :
    boundaryCoefficientDifference 2 = (-3, 3) ∧
    boundaryCoefficientDifference 1 = (-2, -1) ∧
    boundaryCoefficientDifference 0 = (2, 4) := by
  decide

#print axioms quotient_bound_six
#print axioms impossible_exception
#print axioms cubic_color_moment
#print axioms cyclotomic_table

end FourEvenPartsArithmetic
