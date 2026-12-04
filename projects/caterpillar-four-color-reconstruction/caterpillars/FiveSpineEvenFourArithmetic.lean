import Lean

set_option warningAsError true

namespace FiveSpineEvenFourArithmetic

def coefficient (c x y j flag five total : Int) : Int :=
  3*c*(c+1)+2*x*x-2*x*y+2*(total+10)*j+2*(2*total+16)*flag+4*five

def variance (c x y a b : Int) : Int :=
  104*(c-3)^2-(64*(a-9)+24*(b-6))*(c-3)+40*x*x-24*x*y

theorem center_coefficient (s z x x' j j' k five five' : Int)
    (hk : k = 2+j-j') :
    coefficient (4+2*k) x' (-z) j' 0 five' (s+z+12) -
      coefficient 4 x (-z) j 1 five (s+z+12) =
    2*(x'*x'-x*x+z*(x'-x)+k*(6*k+5-s-z)+4+2*(five'-five)) := by
  unfold coefficient
  subst k
  grind

theorem center_variance (s z x x' k : Int) :
    variance (4+2*k) x' (-z) (s+4) (z+8) - variance 4 x (-z) (s+4) (z+8) =
      8*(5*(x'*x'-x*x)+3*z*(x'-x)+k*(52*k+120-16*s-6*z)) := by
  unfold variance
  grind

theorem elimination (s z r squares change : Int)
    (hq : squares+z*r+2*(17-s-z)+4+2*change = 0)
    (hv : 5*squares+3*z*r+2*(224-16*s-6*z) = 0) :
    z*(-r-1) = 11*s-129+5*change ∧ squares = 13*s+3*z-167+3*change := by
  have hpol : z*(-r-1) = -(z*r)-z := by grind
  rw [Int.mul_assoc 3 z r] at hv
  rw [hpol]
  constructor <;> omega

theorem small_even_boundary (s z l d : Int)
    (hz : z ≤ 2) (hl : 0 ≤ l ∧ l ≤ 2*s-25) (hd : -1 ≤ d)
    (he : z*l = 11*s-129+5*d) : False := by
  have hm := Int.mul_le_mul_of_nonneg_right hz hl.1
  omega

theorem small_l_impossible (s z l t d : Int)
    (hs : 14 ≤ s) (hs' : -1 ≤ d)
    (ht : t+l+1 ≤ 2*s-28) (hl : l = 1 ∨ l = 3)
    (he : z*l = 11*s-129+5*d) (ht' : (l+1)*t = 13*s+3*z-167+3*d) : False := by
  rcases hl with h | h <;> subst l <;> omega

def f1Numerator (l : Int) := 33*l*l-104*l+663
def f1Denominator (l : Int) := 2*l*l-65*l+33
def f4Numerator (l : Int) := 55*l*l+116*l+541
def f4Denominator (l : Int) := 2*l*l-47*l+11
def p5Numerator (l : Int) := 11*l*l+82*l-121
def p6Numerator (l : Int) := 11*l*l+116*l-55
def endpointDenominator (l : Int) := 2*l*l-11*l-33

theorem no_integer_interval (n d floor z : Int) (hd : 0 < d)
    (hl : floor*d < n) (hu : n < (floor+1)*d) (h : n = z*d) : False := by
  obtain hlow | hhigh : z ≤ floor ∨ floor+1 ≤ z := by omega
  · have he := Int.mul_le_mul_of_nonneg_right hlow (show 0 ≤ d by omega)
    omega
  · have he := Int.mul_le_mul_of_nonneg_right hhigh (show 0 ≤ d by omega)
    omega

theorem affine_square_lower (l c : Int) (hl : 0 ≤ l) (hc : c+1 ≤ l) :
    l ≤ l*l-c*l := by
  have hm := Int.mul_le_mul_of_nonneg_right (show 1 ≤ l-c by omega) hl
  have he : (l-c)*l = l*l-c*l := by grind
  omega

theorem f1_large (l z : Int) (hl : 1500 ≤ l) (h : f1Numerator l = z*f1Denominator l) : False := by
  have h1 := affine_square_lower l 65 (by omega) (by omega)
  have h2 := affine_square_lower l 1001 (by omega) (by omega)
  have lo : f1Numerator l-16*f1Denominator l = l*l+936*l+135 := by
    unfold f1Numerator f1Denominator
    grind
  have hi : 17*f1Denominator l-f1Numerator l = l*l-1001*l-102 := by
    unfold f1Numerator f1Denominator
    grind
  have hd : 0 < f1Denominator l := by unfold f1Denominator; rw [Int.mul_assoc 2 l l]; omega
  exact no_integer_interval _ _ 16 _ hd (by omega) (by omega) h

theorem f4_large (l z : Int) (hl : 1500 ≤ l) (h : f4Numerator l = z*f4Denominator l) : False := by
  have h1 := affine_square_lower l 47 (by omega) (by omega)
  have h2 := affine_square_lower l 1432 (by omega) (by omega)
  have lo : f4Numerator l-27*f4Denominator l = l*l+1385*l+244 := by
    unfold f4Numerator f4Denominator
    grind
  have hi : 28*f4Denominator l-f4Numerator l = l*l-1432*l-233 := by
    unfold f4Numerator f4Denominator
    grind
  have hd : 0 < f4Denominator l := by unfold f4Denominator; rw [Int.mul_assoc 2 l l]; omega
  exact no_integer_interval _ _ 27 _ hd (by omega) (by omega) h

theorem p5_large (l z : Int) (hl : 200 ≤ l) (h : p5Numerator l = z*endpointDenominator l) : False := by
  have h1 := affine_square_lower l 11 (by omega) (by omega)
  have h2 := affine_square_lower l 148 (by omega) (by omega)
  have lo : p5Numerator l-5*endpointDenominator l = l*l+137*l+44 := by
    unfold p5Numerator endpointDenominator
    grind
  have hi : 6*endpointDenominator l-p5Numerator l = l*l-148*l-77 := by
    unfold p5Numerator endpointDenominator
    grind
  have hd : 0 < endpointDenominator l := by unfold endpointDenominator; rw [Int.mul_assoc 2 l l]; omega
  exact no_integer_interval _ _ 5 _ hd (by omega) (by omega) h

theorem p6_large (l z : Int) (hl : 200 ≤ l) (h : p6Numerator l = z*endpointDenominator l) : False := by
  have h1 := affine_square_lower l 11 (by omega) (by omega)
  have h2 := affine_square_lower l 182 (by omega) (by omega)
  have lo : p6Numerator l-5*endpointDenominator l = l*l+171*l+110 := by
    unfold p6Numerator endpointDenominator
    grind
  have hi : 6*endpointDenominator l-p6Numerator l = l*l-182*l-143 := by
    unfold p6Numerator endpointDenominator
    grind
  have hd : 0 < endpointDenominator l := by unfold endpointDenominator; rw [Int.mul_assoc 2 l l]; omega
  exact no_integer_interval _ _ 5 _ hd (by omega) (by omega) h

def boundaryAllowed (endpoint : Option Int) (num den : Int → Int) (l : Int) : Bool :=
  let n := num l
  let d := den l
  if d = 0 then n == 0 else
  let z := n / d
  if n % d != 0 || z < 3 then false else
  let change : Int := if endpoint = some 5 then 1 else 0
  let sNum := l*z+129-5*change
  let s := sNum / 11
  if sNum % 11 != 0 || s < 14 then false else
  let tNum := 13*s+3*z-167+3*change
  let t := tNum / (l+1)
  if tNum % (l+1) != 0 || t ≤ 0 then false else
  let aNum := 2*s+l+1-t
  let a'Num := 2*s-t-l-9
  let a := aNum / 4
  let a' := a'Num / 4
  aNum % 4 == 0 && a'Num % 4 == 0 && 7 ≤ a && 7 ≤ s-a && 7 ≤ s-4-a' &&
    (match endpoint with | none => decide (7 ≤ a') | some mark => a' == mark)

def boundedCheck (endpoint : Option Int) (num den : Int → Int) (count : Nat) : Bool :=
  (List.range count).all fun i => !boundaryAllowed endpoint num den (2*(i : Int)+5)

set_option maxRecDepth 8192 in
theorem finite_checks :
    boundedCheck none f1Numerator f1Denominator 748 = true ∧
    boundedCheck none f4Numerator f4Denominator 748 = true ∧
    boundedCheck (some 5) p5Numerator endpointDenominator 98 = true ∧
    boundedCheck (some 6) p6Numerator endpointDenominator 98 = true := by
  decide

#print axioms center_coefficient
#print axioms center_variance
#print axioms elimination
#print axioms small_even_boundary
#print axioms small_l_impossible
#print axioms f1_large
#print axioms f4_large
#print axioms p5_large
#print axioms p6_large
#print axioms finite_checks

end FiveSpineEvenFourArithmetic
