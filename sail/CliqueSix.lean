import Lean

namespace Sail.CliqueSix

-- The three block-color consequences used below. The last rule includes the
-- case where the observer is the completer, since its diagonal pair is not red.
structure RedBlocks (α : Type) where
  red : α → α → Prop
  third : α → α → α
  thirdSym : ∀ a b, third a b = third b a
  firstRed : ∀ {a b}, red a b → red a (third a b)
  noRedSail : ∀ {a b x}, red a b → red x a → red x b → ¬ red x (third a b)

theorem externalSeesCompleterBlue {α ι : Type} (s : RedBlocks α) (q : ι → α)
    (clique : ∀ i j, i ≠ j → s.red (q i) (q j)) {i j : ι} (ij : i ≠ j)
    {u : α} (sees : ∀ k, s.red u (q k)) : ¬ s.red u (s.third (q i) (q j)) :=
  s.noRedSail (clique i j ij) (sees i) (sees j)

-- A shared completer puts the first endpoint in the other unordered pair.
-- Reorienting the first pair gives the statement for its second endpoint.
theorem sharedCompleterEndpoint {α ι : Type} [DecidableEq ι] (s : RedBlocks α)
    (q : ι → α) (clique : ∀ i j, i ≠ j → s.red (q i) (q j))
    {i j k l : ι} (ij : i ≠ j) (kl : k ≠ l)
    (same : s.third (q i) (q j) = s.third (q k) (q l)) : i = k ∨ i = l := by
  by_cases ik : i = k
  · exact Or.inl ik
  by_cases il : i = l
  · exact Or.inr il
  have no := s.noRedSail (clique k l kl) (clique i k ik) (clique i l il)
  rw [←same] at no
  exact False.elim (no (s.firstRed (clique i j ij)))

theorem sharedCompleterPairs {α ι : Type} [DecidableEq ι] (s : RedBlocks α)
    (q : ι → α) (clique : ∀ i j, i ≠ j → s.red (q i) (q j))
    {i j k l : ι} (ij : i ≠ j) (kl : k ≠ l)
    (same : s.third (q i) (q j) = s.third (q k) (q l)) :
    (i = k ∧ j = l) ∨ (i = l ∧ j = k) := by
  have a := sharedCompleterEndpoint s q clique ij kl same
  have b := sharedCompleterEndpoint s q clique (Ne.symm ij) kl
    ((s.thirdSym (q j) (q i)).trans same)
  rcases a with h|h <;> rcases b with e|e
  · exact False.elim (ij (h.trans e.symm))
  · exact Or.inl ⟨h,e⟩
  · exact Or.inr ⟨h,e⟩
  · exact False.elim (ij (h.trans e.symm))

-- For each of the other points record the two blue adjacencies.
def votes (p : Bool × Bool → Bool) : List (Bool × Bool) → Nat
  | [] => 0
  | x :: xs => (if p x then 1 else 0) + votes p xs

theorem counts (xs : List (Bool × Bool)) :
    votes (fun x => x.1) xs + votes (fun x => x.2) xs +
      votes (fun x => !x.1 && !x.2) xs = xs.length + votes (fun x => x.1 && x.2) xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    rcases x with ⟨a,b⟩
    cases a <;> cases b <;> simp [votes] at * <;> omega

theorem blueEdgeBound (xs : List (Bool × Bool)) (d₁ d₂ r pairs : Nat)
    (first : 2*d₁ = votes (fun x => x.1) xs + 1)
    (second : 2*d₂ = votes (fun x => x.2) xs + 1)
    (cap₁ : votes (fun x => x.1 && x.2) xs ≤ d₁)
    (cap₂ : votes (fun x => x.1 && x.2) xs ≤ d₂)
    (clique : r ≤ votes (fun x => !x.1 && !x.2) xs)
    (completers : pairs ≤ votes (fun x => x.1 && x.2) xs) :
    r + 3*pairs ≤ xs.length + 2 := by
  have h := counts xs
  omega

#print axioms externalSeesCompleterBlue
#print axioms sharedCompleterEndpoint
#print axioms sharedCompleterPairs
#print axioms blueEdgeBound
end Sail.CliqueSix
