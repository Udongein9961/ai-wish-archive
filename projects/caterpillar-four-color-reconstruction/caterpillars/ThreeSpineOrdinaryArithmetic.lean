import Lean

set_option warningAsError true

namespace ThreeSpineOrdinaryArithmetic

def tripleStatistic (a b c : Int) : Int :=
  9 * ((a-4)^2 + (b-4)^2 + (c-4)^2) -
    6 * (b-4) * (a+c-8) + 2 * (a-4) * (c-4)

def pairStatistic (a c : Int) : Int :=
  9 * ((a-4)^2 + (c-4)^2) - 6 * (a-4) * (c-4)

theorem center_two_difference (a c : Int) :
    tripleStatistic a 2 c - tripleStatistic 2 (a+c-2) 2 =
      -16 * (a*c-a-c) := by
  unfold tripleStatistic
  grind

theorem endpoint_two_difference (n b b' : Int) :
    tripleStatistic 2 b (n-b-2) - tripleStatistic 2 b' (n-b'-2) =
      8 * (b-b') * (-3*n+3*b+3*b'+8) := by
  unfold tripleStatistic
  grind

theorem endpoint_two_injective (n b b' : Int)
    (h : tripleStatistic 2 b (n-b-2) = tripleStatistic 2 b' (n-b'-2)) :
    b = b' := by
  have hf : -3*n+3*b+3*b'+8 ≠ 0 := by omega
  have hzero : 8 * (b-b') * (-3*n+3*b+3*b'+8) = 0 := by
    rw [← endpoint_two_difference, h, Int.sub_self]
  by_cases heq : b = b'
  · exact heq
  · have hdiff : b-b' ≠ 0 := by omega
    exact False.elim (Int.mul_ne_zero (Int.mul_ne_zero (by decide) hdiff) hf hzero)

theorem three_vs_two_difference (a c : Int) :
    tripleStatistic a 1 c - pairStatistic 2 (a+c-1) - 72 =
      -16 * (a-1) * (c-1) := by
  unfold tripleStatistic pairStatistic
  grind

def fifthOffset (a b c : Nat) : Nat :=
  (if b = 4 then 1 else 0) +
  (if a = 3 then 2 else 0) +
  (if c = 3 then 2 else 0) +
  (if a = 3 ∧ c = 3 then 1 else 0)

theorem fifth_offset_bound (a b c : Nat) : fifthOffset a b c ≤ 6 := by
  by_cases ha : a = 3 <;> by_cases hb : b = 4 <;> by_cases hc : c = 3 <;>
    simp [fifthOffset, ha, hb, hc]

theorem maximal_fifth_offset (a b c : Nat) (h : fifthOffset a b c = 6) :
    a = 3 ∧ b = 4 ∧ c = 3 := by
  by_cases ha : a = 3 <;> by_cases hb : b = 4 <;> by_cases hc : c = 3 <;>
    simp_all [fifthOffset]

private theorem recover_ordered (a b c a' b' c' : Nat)
    (ha' : 3 ≤ a') (hc' : 3 ≤ c')
    (hn : a+b+c = a'+b'+c') (hlt : b < b')
    (hmod : b % 6 = b' % 6)
    (hcoef : b+1+fifthOffset a b c = b'+1+fifthOffset a' b' c') : False := by
  have hbound := fifth_offset_bound a b c
  have hoff : fifthOffset a b c = 6 := by omega
  have hmax := maximal_fifth_offset a b c hoff
  omega

theorem recover_large_center (a b c a' b' c' : Nat)
    (ha : 3 ≤ a) (hc : 3 ≤ c) (ha' : 3 ≤ a') (hc' : 3 ≤ c')
    (hn : a+b+c = a'+b'+c') (hmod : b % 6 = b' % 6)
    (hcoef : b+1+fifthOffset a b c = b'+1+fifthOffset a' b' c') : b = b' := by
  rcases Nat.lt_trichotomy b b' with hlt | heq | hgt
  · exact False.elim (recover_ordered a b c a' b' c' ha' hc' hn hlt hmod hcoef)
  · exact heq
  · exact False.elim (recover_ordered a' b' c' a b c ha hc hn.symm hgt hmod.symm hcoef.symm)

#print axioms center_two_difference
#print axioms endpoint_two_injective
#print axioms three_vs_two_difference
#print axioms recover_large_center

end ThreeSpineOrdinaryArithmetic
