import Lean

set_option warningAsError true

namespace FourSpineArithmetic

def variance (a b c d : Int) : Int :=
  27*(a*a + b*b + c*c + d*d) - 18*(a*b + b*c + c*d) + 6*(a*c + b*d) - 2*a*d

theorem variance_difference (A B S x y : Int) :
    variance x (x+B-S) (A-x) (S-x) - variance y (y+B-S) (A-y) (S-y) =
      16*(x-y)*(5*(x+y-S)-3*(A-B)) := by
  unfold variance
  grind

private def twiceSecond (u v w : Int) : Int :=
  2*(u+w) + (v+w)*(v+w-1)

private def sixThird (u v w : Int) : Int :=
  6*(u+v+(v+w)*(u+w)-w) + (v+w)*(v+w-1)*(v+w-2)

-- The words of weight seven, eight, and nine are in the order of the proof table.
private def weightSeven (a b c d : Int) : List (Int × Int × Int) :=
  [(a+c,b,d), (a+d,b,c), (a+c,d,b), (a+d,c,b), (b+d,a,c), (b+d,c,a)]

private def weightEight (a b c d : Int) : List (Int × Int × Int) :=
  [(a,b+d,c), (a+c,0,b+d), (b,a+c,d), (b,a+d,c),
   (c,a+d,b), (d,a+c,b), (b+d,0,a+c), (c,b+d,a)]

private def weightNine (a b c d : Int) : List (Int × Int × Int) :=
  [(a,c,b+d), (c,a,b+d), (b,c,a+d), (b,d,a+c), (c,b,a+d), (d,b,a+c)]

private def tally (f : Int → Int → Int → Int) (words : List (Int × Int × Int)) : Int :=
  (words.map (fun (u,v,w) => f u v w)).sum

def twiceNine (a b c d : Int) : Int :=
  tally twiceSecond (weightSeven a b c d) +
    2*tally (fun _ v w => v+w) (weightEight a b c d) + 12

def sixTen (a b c d : Int) : Int :=
  tally sixThird (weightSeven a b c d) + 3*tally twiceSecond (weightEight a b c d) +
    6*tally (fun _ v w => v+w) (weightNine a b c d) + 12

theorem ninth_coefficient (A B S x : Int) :
    twiceNine x (x+B-S) (A-x) (S-x) =
      2*(2*(A*A+A*B+B*B) - 2*(A+B)*S + 7*(A+B) + S*S + 3*S + 6) := by
  simp [twiceNine, tally, weightSeven, weightEight, twiceSecond]
  grind

theorem tenth_difference (A B S x y : Int) :
    sixTen x (x+B-S) (A-x) (S-x) - sixTen y (y+B-S) (A-y) (S-y) =
      6*(x-y)*(3*(x+y-S)-2*(A-B)) := by
  simp [sixTen, tally, weightSeven, weightEight, weightNine, sixThird, twiceSecond]
  grind

theorem integer_parameters (A B S x y : Int) (hAB : B ≤ A) (hxy : x < y)
    (hV : variance x (x+B-S) (A-x) (S-x) = variance y (y+B-S) (A-y) (S-y)) :
    ∃ k : Int, 0 ≤ k ∧ A-B = 5*k ∧ x+y = S+3*k := by
  have hdiff := variance_difference A B S x y
  rw [hV, Int.sub_self] at hdiff
  have hnonzero : 16*(x-y) ≠ 0 := Int.mul_ne_zero (by decide) (by omega)
  have hfactor : 5*(x+y-S)-3*(A-B) = 0 := by
    rcases Int.mul_eq_zero.mp hdiff.symm with h | h
    · exact False.elim (hnonzero h)
    · exact h
  refine ⟨(A-B)/5, ?_, ?_, ?_⟩ <;> omega

private def countAt (m a b : Int) : Int :=
  (if a=m then 1 else 0) + (if b=m then 2 else 0)

theorem minimum_excluded (m A B S x y k : Int)
    (hk : 0 < k) (hAB : A-B = 5*k) (hSum : x+y = S+3*k)
    (ha : m ≤ x) (hb : m ≤ x+B-S) (hc : m ≤ A-y) (hd : m ≤ S-y)
    (hcount : countAt m x (x+B-S) = countAt m (S-y) (A-y)) :
    m < x ∧ m < x+B-S ∧ m < A-y ∧ m < S-y := by
  by_cases ha' : x = m <;> by_cases hb' : x+B-S = m <;>
    by_cases hc' : A-y = m <;> by_cases hd' : S-y = m <;>
    simp [countAt, ha', hb', hc', hd'] at hcount <;> omega

theorem six_exception (A B S x y k : Int)
    (hxy : x < y) (hk : 0 < k) (hAB : A-B = 5*k) (hSum : x+y = S+3*k)
    (hb : 6 ≤ x+B-S)
    (hcount : k*(y-x) + countAt 6 x (x+B-S) = countAt 6 (S-y) (A-y)) :
    k = 1 ∧ x = 9 ∧ y = 10 ∧ S = 16 ∧ A = B+5 ∧ 14 ≤ B := by
  have hc' : A-y ≠ 6 := by omega
  have hprod : 0 < k*(y-x) := Int.mul_pos hk (by omega)
  have hleft : 0 ≤ countAt 6 x (x+B-S) := by
    unfold countAt
    split <;> split <;> omega
  have hright : countAt 6 (S-y) (A-y) = if S-y = 6 then 1 else 0 := by
    simp [countAt, hc']
  rw [hright] at hcount
  have hd' : S-y = 6 := by
    by_cases hd : S-y = 6
    · exact hd
    · rw [if_neg hd] at hcount
      omega
  rw [if_pos hd'] at hcount
  have hnoB : x+B-S ≠ 6 := by
    intro hB
    have hl : 2 ≤ countAt 6 x (x+B-S) := by
      unfold countAt
      rw [if_pos hB]
      split <;> omega
    omega
  have hk1 : k = 1 := by
    have hle := Int.mul_le_mul_of_nonneg_left (show 1 ≤ y-x by omega) (show 0 ≤ k by omega)
    omega
  rw [hk1, Int.one_mul] at hcount
  omega

theorem shifted_variance (a b d h : Int) :
    variance (a+h-3) (b+h-4) 1 (d-h-2) - variance (a-3) (b-3) (h+1) (d-3) =
      16*((2*h+1)*a + 3*(h-1)*b - (2*h-3)*d + 2*h*h - 17*h) := by
  unfold variance
  grind

private def twiceShiftTen (a b d h : Int) : Int :=
  a*a + 4*a*h + 11*a - b*b + 2*b*h - b - 2*d*h + 8*d + 2*h*h - 14*h + 78

private def sixSpecialTen (a b d : Int) : Int :=
  18*(a+b) + 24*d + 180 + 3*(a+4)*(a+3) + 3*(b+4)*(b+3)

theorem shifted_tenth_identity (a b d h : Int) :
    sixTen (a+h) (b+h-1) 4 (d+1-h) - sixTen a b (h+4) d +
        sixSpecialTen (a+h) (b+h-1) (d+1-h) =
      3*twiceShiftTen a b d h := by
  simp [sixTen, tally, weightSeven, weightEight, weightNine, sixThird, twiceSecond,
    sixSpecialTen, twiceShiftTen]
  grind

theorem large_endpoint_gap (a d h : Int)
    (heq : (2*h-3)*d = (5*h-2)*a + 2*h*h + 4*h - 21) :
    (2*h-3)*twiceShiftTen a (a+7) d h =
      2*(a*(h*h+9*h-2) + h*h + 59*h - 117) := by
  have hexpand := congrArg (fun x : Int => (8-2*h)*x) heq
  unfold twiceShiftTen
  grind

theorem five_endpoint_gap (d h : Int)
    (heq : (2*h-3)*d = 2*h*h + 26*h - 28) :
    (2*h-3)*(twiceShiftTen 5 11 d h - 2*(h+11)) =
      2*(5*h*h + 97*h - 118) := by
  have hexpand := congrArg (fun x : Int => (8-2*h)*x) heq
  unfold twiceShiftTen
  grind

theorem shifted_gaps_positive (a h : Int) (ha : 0 ≤ a) (hh : 2 ≤ h) :
    0 < a*(h*h+9*h-2) + h*h + 59*h - 117 - 3*(2*h-3) ∧
    0 < 5*h*h + 97*h - 118 - 2*(2*h-3) := by
  have hsquare : 4 ≤ h*h := by
    calc
      4 = 2*2 := by decide
      _ ≤ h*2 := Int.mul_le_mul_of_nonneg_right hh (by decide)
      _ ≤ h*h := Int.mul_le_mul_of_nonneg_left hh (by omega)
  have hprod := Int.mul_nonneg ha (show 0 ≤ h*h+9*h-2 by omega)
  have hfactor : 5*h*h = 5*(h*h) := by grind
  omega

private def centeredVariance (a b c d : Int) : Int :=
  variance (a-3) (b-3) (c-3) (d-3)

theorem three_leaf_small_cases (g j : Int) :
    centeredVariance 3 4 4 (j+1) - centeredVariance 3 5 4 j = 48*(j-4) ∧
    centeredVariance 3 4 (3*g-11) (g-1) - centeredVariance 3 (3*g-12) g 4 = 48*(2*g-11) ∧
    centeredVariance 3 4 g (j+1) - centeredVariance 3 5 g j = 48*(j-4) ∧
    centeredVariance 4 3 4 6 - centeredVariance 4 3 5 5 = 64 := by
  unfold centeredVariance variance
  grind

theorem three_leaf_both_ends (h j : Int) :
    centeredVariance 3 4 (3*h+j-4) (h+j-1) - centeredVariance 3 (3*h-1) (h+j) j =
      48*((3*h-5)*(j-5) + 5*h-9) := by
  unfold centeredVariance variance
  grind

theorem three_leaf_exception_difference (h j : Int) :
    centeredVariance 3 (h+3*j-11) (h+j-3) 4 - centeredVariance 3 h (h+3*j-10) j =
      48*((j-4)*(h-6)-1) := by
  unfold centeredVariance variance
  grind

theorem three_leaf_exception (j h : Int) (hj : 5 ≤ j)
    (hprod : (j-4)*(h-6) = 1) : j=5 ∧ h=7 := by
  have hpos : 0 < h-6 := by
    by_cases hp : 0 < h-6
    · exact hp
    · have hnonpos := Int.mul_nonpos_of_nonneg_of_nonpos
        (show 0 ≤ j-4 by omega) (show h-6 ≤ 0 by omega)
      omega
  have hl := Int.mul_le_mul_of_nonneg_left (show 1 ≤ h-6 by omega) (show 0 ≤ j-4 by omega)
  have hj5 : j = 5 := by omega
  subst j
  omega

theorem three_leaf_inner_cases (g j h : Int) :
    centeredVariance 4 3 4 (3*g-10) - centeredVariance (2*g-7) 3 g 5 =
      16*(6*(g-6)*(g-6)+23*(g-6)+16) ∧
    centeredVariance 4 3 (j-1) (3*h+j+2) - centeredVariance (2*h+5) 3 (h+j) j =
      16*(h*(4*j+6*h-3)+2*j-1) ∧
    centeredVariance (j-1) 3 4 (3*g+j-14) - centeredVariance (2*g+j-11) 3 g j =
      32*((2*g-8)*(j-6) + 3*(g-5)*(g-5)+9*(g-5)+4) := by
  unfold centeredVariance variance
  grind

theorem three_leaf_inner_equal (e g j z : Int) (hz : 3*z = e+g-j-3) :
    centeredVariance (e-2*z) 3 (g-z) (j+3*z) - centeredVariance e 3 g j =
      32*z*(e+g+j-9) := by
  have hmul := congrArg (fun t : Int => t*z) hz
  unfold centeredVariance variance
  grind

theorem three_leaf_end_equal (f g j z : Int) (hz : 2*z = f-g+j-3) :
    centeredVariance 3 (f-3*z) (g+2*z) (j+z) - centeredVariance 3 f g j =
      48*z*(z-g+4*j-9) := by
  have hmul := congrArg (fun t : Int => t*z) hz
  unfold centeredVariance variance
  grind

private def twiceEndContribution (T c : Int) : Int :=
  2*(2*T+9-c) + (c+3)*(c+2)

theorem three_leaf_ninth_gap (T f g j z : Int) (hT : T=3+f+g+j)
    (hz : 2*z = f-g+j-3) :
    2*z*((3+j+z)+(3+j)-2*T+3) +
      twiceEndContribution T (g+2*z) - twiceEndContribution T g = 2*z*(3*z-2*f+6) := by
  have hmulT := congrArg (fun t : Int => t*z) hT
  have hmulZ := congrArg (fun t : Int => t*z) hz
  unfold twiceEndContribution
  grind

theorem three_leaf_ninth_separates (m j correction : Int) (hm : 2 ≤ m) (hj : 5 ≤ j)
    (hne : m-j+2 ≠ 0) (hc : -5 ≤ correction ∧ correction ≤ 5) :
    -3*(m-j+2)*(m+j-4) + correction ≠ 0 := by
  have ht : 3 ≤ m+j-4 := by omega
  have hpos : 0 ≤ m+j-4 := by omega
  by_cases he : 0 < m-j+2
  · have hlow : -3*(m-j+2) ≤ -3 := by omega
    have hh := Int.mul_le_mul_of_nonneg_right hlow hpos
    omega
  · have hhigh : 3 ≤ -3*(m-j+2) := by omega
    have hh := Int.mul_le_mul_of_nonneg_right hhigh hpos
    omega

#print axioms variance_difference
#print axioms ninth_coefficient
#print axioms tenth_difference
#print axioms integer_parameters
#print axioms minimum_excluded
#print axioms six_exception
#print axioms shifted_variance
#print axioms shifted_tenth_identity
#print axioms large_endpoint_gap
#print axioms five_endpoint_gap
#print axioms shifted_gaps_positive
#print axioms three_leaf_small_cases
#print axioms three_leaf_both_ends
#print axioms three_leaf_exception_difference
#print axioms three_leaf_exception
#print axioms three_leaf_inner_cases
#print axioms three_leaf_inner_equal
#print axioms three_leaf_end_equal
#print axioms three_leaf_ninth_gap
#print axioms three_leaf_ninth_separates

end FourSpineArithmetic
