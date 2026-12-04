import Lean

set_option warningAsError true

namespace BlockReversal

/-- Coefficients are listed from constant term upward, at the point `-d`. -/
def value (d : Int) : List Int → Int
  | [] => 0
  | a :: as => a - d * value d as

private theorem value_mod (d a : Int) (as : List Int) :
    value d (a :: as) % d = a % d := by
  simp [value, Int.sub_emod]

theorem nonzero_of_leading_digit (d a : Int) (as : List Int) (ha : a % d ≠ 0) :
    value d (a :: as) ≠ 0 := by
  intro he
  exact ha ((value_mod d a as).symm.trans (by simp [he]))

def InRange (d : Int) (xs : List Int) : Prop := ∀ a ∈ xs, 1 ≤ a ∧ a ≤ d

private theorem bounded_digits (d a b : Int)
    (ha : 1 ≤ a ∧ a ≤ d) (hb : 1 ≤ b ∧ b ≤ d) (he : a % d = b % d) : a = b := by
  by_cases hac : a = d
  · subst a
    by_cases hbc : b = d
    · exact hbc.symm
    · rw [Int.emod_self, Int.emod_eq_of_lt (by omega) (by omega : b < d)] at he
      omega
  · have ha' : a < d := by omega
    by_cases hbc : b = d
    · subst b
      rw [Int.emod_eq_of_lt (by omega) ha', Int.emod_self] at he
      omega
    · rw [Int.emod_eq_of_lt (by omega) ha', Int.emod_eq_of_lt (by omega) (by omega : b < d)] at he
      exact he

theorem same_length_injective (d : Int) (xs ys : List Int)
    (hx : InRange d xs) (hy : InRange d ys) (hlen : xs.length = ys.length)
    (he : value d xs = value d ys) : xs = ys := by
  induction xs generalizing ys with
  | nil =>
    cases ys <;> simp_all
  | cons a as ih =>
    cases ys with
    | nil => simp at hlen
    | cons b bs =>
      have hMod := congrArg (fun z : Int => z % d) he
      simp only [value_mod] at hMod
      have hHead := bounded_digits d a b (hx a List.mem_cons_self)
        (hy b List.mem_cons_self) hMod
      subst b
      have hProd : d * value d as = d * value d bs := by
        simp only [value] at he
        omega
      have hDigit := hx a List.mem_cons_self
      have hTail : value d as = value d bs := Int.eq_of_mul_eq_mul_left (by omega) hProd
      have hLenTail : as.length = bs.length := Nat.succ.inj hlen
      have hRest := ih bs (fun z hz => hx z (List.mem_cons_of_mem _ hz))
        (fun z hz => hy z (List.mem_cons_of_mem _ hz)) hLenTail hTail
      rw [hRest]

def align (n : Nat) (xs : List Int) : List Int := List.replicate (n - xs.length) 0 ++ xs

/-- The farthest outward digit, when present, is nonzero modulo `d`. -/
def ValidOuter (d : Int) (xs : List Int) : Prop :=
  InRange d xs ∧ ∀ a as, xs = a :: as → a < d

private theorem short_mod (d : Int) (n : Nat) (xs : List Int) (h : xs.length < n) :
    value d (align n xs) % d = 0 := by
  have hRep : n - xs.length = (n - xs.length - 1) + 1 := by omega
  unfold align
  rw [hRep]
  simp only [List.replicate_succ, List.cons_append, value_mod, Int.zero_emod]

private theorem long_mod (d : Int) (n : Nat) (xs : List Int) (h : xs.length = n)
    (hn : 0 < n) (hx : ValidOuter d xs) : value d (align n xs) % d ≠ 0 := by
  cases xs with
  | nil => simp at h; omega
  | cons a as =>
    have ha := hx.1 a List.mem_cons_self
    have hd := hx.2 a as rfl
    simp [align, h, value_mod, Int.emod_eq_of_lt (by omega : 0 ≤ a) hd]
    omega

/-- With zeros used only as padding, distinct valid words have distinct values. -/
theorem aligned_injective (d : Int) (xs ys : List Int)
    (hx : ValidOuter d xs) (hy : ValidOuter d ys)
    (h : value d (align (max xs.length ys.length) xs) =
      value d (align (max xs.length ys.length) ys)) : xs = ys := by
  rcases Nat.lt_trichotomy xs.length ys.length with hlt | heq | hgt
  · rw [Nat.max_eq_right (by omega)] at h
    have hl := short_mod d ys.length xs hlt
    have hr := long_mod d ys.length ys rfl (by omega) hy
    rw [h] at hl
    exact False.elim (hr hl)
  · simp only [heq, Nat.max_self, align, Nat.sub_self, List.replicate_zero, List.nil_append] at h
    exact same_length_injective d xs ys hx.1 hy.1 heq h
  · rw [Nat.max_eq_left (by omega)] at h
    have hr := short_mod d xs.length ys hgt
    have hl := long_mod d xs.length xs rfl (by omega) hx
    rw [← h] at hr
    exact False.elim (hl hr)

#print axioms nonzero_of_leading_digit
#print axioms aligned_injective

end BlockReversal
