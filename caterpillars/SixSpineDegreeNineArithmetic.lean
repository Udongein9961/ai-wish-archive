import Lean

set_option warningAsError true

namespace SixSpineDegreeNineArithmetic

def properWords : Nat → List (List Nat)
  | 0 => [[]]
  | n + 1 => (properWords n).flatMap fun tail =>
    ((List.range 4).filter fun c => tail.head? != some c).map (fun c => c :: tail)

def cost (leaves word : List Nat) : Nat :=
  ((leaves.zip word).map fun (e,c) => if c = 0 then e else c).sum

def minWordCost (leaves : List Nat) : Nat :=
  ((properWords 6).map (cost leaves)).foldl min 18

set_option maxRecDepth 16384 in
theorem two_leaf_floor : minWordCost [2,2,2,2,2,2] = 9 := by
  decide +kernel

set_option maxRecDepth 16384 in
theorem one_leaf_at_any_position :
    ((List.range 6).all fun j =>
      ((properWords 6).any fun word =>
        word[j]? = some 0 ∧ (word.filter (· = 0)).length = 1 ∧ word.sum = 7)) = true := by
  decide +kernel

theorem excluded_large_zero (e b c p : Nat) (he : 5 ≤ e)
    (h : 7 ≤ p ∨ (2 ≤ b ∧ 5 ≤ p) ∨ (2 ≤ b ∧ 2 ≤ c ∧ 3 ≤ p)) :
    11 < e + (if 7 ≤ p then 0 else if 5 ≤ p then b else b+c) + p := by
  rcases h with h | ⟨hb,hp⟩ | ⟨hb,hc,hp⟩
  · simp [h]
    omega
  · split <;> simp_all <;> omega
  · split
    · omega
    · split <;> simp_all <;> omega

theorem residue_cover (e : Nat) (he : 5 ≤ e) :
    5 ≤ 5 + (e-5)%6 ∧ 5 + (e-5)%6 ≤ 10 ∧
    5 + (e-5)%6 + 6*((e-5)/6) = e := by omega

def points : List (Nat × Nat) :=
  [(7,2),(7,3),(7,4),(7,5),(8,2),(8,3),(9,2),(9,4),(9,5),(9,6),
   (27,4),(27,8),(27,9),(27,13),(49,44)]

def safePoint (p : Nat × Nat) : Bool :=
  let (m,q) := p
  (List.range 4).all fun c =>
    let f := (((List.range 4).filter (· ≠ c)).map fun d => q^d).sum % m
    f^6%m = 1 ∨ f^5%m = 0

theorem evaluation_periods : points.all safePoint = true := by decide +kernel

theorem binomial_shift_numerator (x k : Int) :
    (x+6*k)*(x+6*k-1)-x*(x-1) = 6*k*(2*x+6*k-1) := by grind

theorem alternating_squares (a b : Int) :
    2 * (a*(a-1)+b*(b-1)) = (a+b)^2+(a-b)^2-2*(a+b) := by grind

theorem fixed_square_difference (w z : Int) :
    w^2-z^2 = (w-z)*(w+z) := by grind

theorem cancel_cubic_at_fixed_sum (a b c d k : Int) (h₁ : a+b=k) (h₂ : c+d=k) :
    2 * (a^3+b^3-c^3-d^3) = 3*k*(a^2+b^2-c^2-d^2) := by
  have hb : b=k-a := by omega
  have hd : d=k-c := by omega
  rw [hb,hd]
  grind

theorem endpoint_c_difference_even (r b c : Int)
    (h : 2*r*b+3*c = 0) : c % 2 = 0 := by
  rw [Int.mul_assoc] at h
  omega

theorem endpoint_b_sum_odd (r h a k : Int) (hEven : h % 2 = 0)
    (hEq : (24*r+33)*h-20*a*r-18*a-4*k*r-15*k-22*r*r-53*r-45 = 0) :
    (k+r+2)%2 = 1 := by
  have hPolynomial : (24*r+33)*h-20*a*r-18*a-4*k*r-15*k-22*r*r-53*r-45 =
      h+k+r+1 + 2*(12*r*h+16*h-10*a*r-9*a-2*k*r-8*k-11*r*r-27*r-23) := by
    grind
  rw [hPolynomial] at hEq
  omega

def extraPoints : List (Nat × Nat) := [(37,6),(25,7),(16,3),(16,5),(16,7)]

theorem extra_evaluation_periods :
    (extraPoints.all fun (m,q) =>
      (List.range 4).all fun c =>
      let f := (((List.range 4).filter (· ≠ c)).map fun d => q^d).sum % m
      f^12%m = 1 ∨ f^5%m = 0) = true := by decide +kernel

def reflectedDeterminant (first : Bool) : List Int → Int
  | [a,b,c,d,e,f] =>
    let A := a+c+e
    let B := b+d+f
    let K := 2*(b+e)+c+d
    let r := d-c+1
    let Fw := 19*(A-B)-46*(r+1)
    let Gw := -4*A+182*B-31*K-184*b-58*c+6
    let Fi := if first then 11*A+13*B-12*K-36*c-26+10*r else -A+B-18*c+10*r
    let Gi := if first then 4*A-98*B+K+40*b+334*c-138 else 16*A-38*B-11*K+40*b+130*c-74
    Fi*Gw-Fw*Gi
  | _ => 0

def shiftReflected (i : Nat) (x : List Int) : List Int :=
  x.zipIdx.map fun (v,j) => if i = j then v+12 else v

theorem first_reflected_determinant_samples :
    ((List.range 7).all fun i =>
      reflectedDeterminant true (shiftReflected i [11,11,12,11,10,12]) % 16 = 8) = true := by
  decide +kernel

theorem second_reflected_determinant_samples :
    ((List.range 7).all fun i =>
      reflectedDeterminant false (shiftReflected i [17,17,18,17,16,12]) % 4 = 2) = true := by
  decide +kernel

theorem reflected_products_degree_two (a b c d : Int) :
    ((a+12*b)*(c+12*d)-a*c-12*(a*d+b*c)) % 16 = 0 := by
  have h : (a+12*b)*(c+12*d)-a*c-12*(a*d+b*c) = 16*(9*b*d) := by grind
  rw [h]
  omega

#print axioms two_leaf_floor
#print axioms one_leaf_at_any_position
#print axioms excluded_large_zero
#print axioms residue_cover
#print axioms evaluation_periods
#print axioms binomial_shift_numerator
#print axioms alternating_squares
#print axioms fixed_square_difference
#print axioms cancel_cubic_at_fixed_sum
#print axioms endpoint_c_difference_even
#print axioms endpoint_b_sum_odd
#print axioms extra_evaluation_periods
#print axioms first_reflected_determinant_samples
#print axioms second_reflected_determinant_samples
#print axioms reflected_products_degree_two

end SixSpineDegreeNineArithmetic
