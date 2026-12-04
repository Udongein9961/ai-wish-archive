import Lean

set_option warningAsError true

namespace SixSpineDegreeNineOddThreeEndpoint

theorem swapped_order_gap (w dh dk : Int)
    (phase : w % 6 = 0) (next : 2*dk = w) (signed : 4*dh = 7*dk)
    (nonzero : w ≠ 0) : w ≤ -24 ∨ 24 ≤ w := by omega

theorem fifth_order_amplitude (w : Int) (large : w ≤ -24 ∨ 24 ≤ w) :
    4*w < -(36*2) ∨ 36*2 < 4*w := by omega

theorem square_phase (z w : Int) (even : z % 2 = 0) (same : (w-z) % 4 = 0) :
    (w*w-z*z) % 16 = 0 := by
  let a := (w-z)/4
  let b := (w+z)/4
  have ha : w-z = 4*a := by dsimp [a]; omega
  have hb : w+z = 4*b := by dsimp [b]; omega
  have h : w*w-z*z = 16*(a*b) := calc
    w*w-z*z = (w-z)*(w+z) := by grind
    _ = 16*(a*b) := by rw [ha, hb]; grind
  omega

theorem correction_gap (s delta : Int) (phase : s % 16 = 0)
    (bounded : -4 ≤ delta ∧ delta ≤ 4) (same : s = -2*delta) :
    s = 0 ∧ delta = 0 := by omega

theorem reflected_direction (z g f u v : Int)
    (positive : z > 0) (evenz : z % 2 = 0) (eveng : g % 2 = 0)
    (oddf : f % 2 = 1) (hu : u = 0 ∨ u = 1) (hv : v = 0 ∨ v = 1)
    (outer : v = 1 → g = 0) :
    -z*(2*g-1) + u*(4-f-g) + v*(f-4) ≠ 0 := by
  rcases hu with rfl | rfl <;> rcases hv with rfl | rfl
  · have h : 2*g-1 ≠ 0 := by omega
    simpa only [Int.zero_mul, Int.add_zero] using
      (Int.mul_ne_zero (by omega : -z ≠ 0) h)
  · have hg : g = 0 := outer rfl
    simp [hg]
    omega
  · have hz : z = 2*(z/2) := by omega
    have he : -z*(2*g-1) = 2*(-(z/2)*(2*g-1)) := by grind
    intro h
    simp only [Int.one_mul, Int.zero_mul, Int.add_zero] at h
    rw [he] at h
    omega
  · have hg : g = 0 := outer rfl
    simp [hg]
    omega

#print axioms swapped_order_gap
#print axioms fifth_order_amplitude
#print axioms square_phase
#print axioms correction_gap
#print axioms reflected_direction

end SixSpineDegreeNineOddThreeEndpoint
