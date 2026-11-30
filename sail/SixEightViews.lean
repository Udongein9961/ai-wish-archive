import Lean

namespace Sail.SixEightViews

/-- The six required private-pair completions saturate both missing
    roots' codegree bounds whenever their degrees are at most eight. -/
theorem fourSignatureSaturates (atRoot exterior commonFree d e : Nat)
    (hcover : 6 ≤ atRoot + exterior) (hr : atRoot ≤ 2)
    (he : exterior ≤ commonFree + 1) (hd : 5 + commonFree ≤ d)
    (hf : 5 + commonFree ≤ e) (dmax : d ≤ 8) (emax : e ≤ 8) :
    atRoot = 2 ∧ exterior = 4 ∧ commonFree = 3 ∧ d = 8 ∧ e = 8 := by omega

/-- The degree patterns at sum 46 with maximum eight. -/
theorem sum46 (a b c d e f : Nat) (hi : a ≤ 8) (lo : 6 ≤ f)
    (h1 : b ≤ a) (h2 : c ≤ b) (h3 : d ≤ c) (h4 : e ≤ d) (h5 : f ≤ e)
    (s : a+b+c+d+e+f = 46) :
    a = 8 ∧ b = 8 ∧ c = 8 ∧ d = 8 ∧ ((e = 8 ∧ f = 6) ∨ (e = 7 ∧ f = 7)) := by
  omega

/-- If at least five vertices have degree eight under the general sum
    bound of 46, the final point has degree six. -/
theorem fiveEights (d : Nat) (lo : 6 ≤ d) (hi : 5*8+d ≤ 46) : d = 6 := by omega

/-- The compulsory completions still saturate when one omitted root
    may have degree nine but its partner has degree at most eight. -/
theorem fourSignatureOneLarge (atRoot exterior commonFree d : Nat)
    (hcover : 6 ≤ atRoot + exterior) (hr : atRoot ≤ 2)
    (he : exterior ≤ commonFree + 1) (hd : 5 + commonFree ≤ d)
    (dmax : d ≤ 8) :
    atRoot = 2 ∧ exterior = 4 ∧ commonFree = 3 ∧ d = 8 := by omega

theorem uniqueEightSum (b c d e f : Nat) (hb : b ≤ 7) (hc : c ≤ b)
    (hd : d ≤ c) (he : e ≤ d) (hf : f ≤ e) : 8+b+c+d+e+f ≤ 43 := by omega

#print axioms fourSignatureSaturates
#print axioms sum46
#print axioms fiveEights
#print axioms fourSignatureOneLarge
#print axioms uniqueEightSum

end Sail.SixEightViews
