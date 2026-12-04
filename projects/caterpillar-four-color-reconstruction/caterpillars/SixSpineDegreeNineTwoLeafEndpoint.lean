import Std

set_option warningAsError true

namespace SixSpineDegreeNineTwoLeafEndpoint

theorem recover (A B K b c b' c' : Int) (hA : A % 2 = 1)
    (hJ : 2*(b+b'-K-2)*(b'-b) + 3*(c'-c) = 0)
    (hW :
      (-46+9*A+24*B-78*K+78*(b+b')-39*(c+c'))*(b'-b) +
      (70-27*A-18*B+45*K-39*(b+b')+45*(c+c'))*(c'-c) = 0) :
    b' = b ∧ c' = c := by
  let P := -46+9*A+24*B-78*K+78*(b+b')-39*(c+c')
  let Q := 70-27*A-18*B+45*K-39*(b+b')+45*(c+c')
  let R := b+b'-K-2
  have hJ' : 2*(R*(b'-b)) + 3*(c'-c) = 0 := by
    change 2*R*(b'-b) + 3*(c'-c) = 0 at hJ
    simpa [Int.mul_assoc] using hJ
  have hEven : (c+c') % 2 = 0 := by omega
  have hOdd : P % 2 = 1 := by dsimp [P]; omega
  change P*(b'-b)+Q*(c'-c) = 0 at hW
  have hzero : (3*P - 2*(R*Q))*(b'-b) = 0 := by
    calc
      (3*P-2*(R*Q))*(b'-b) =
        3*(P*(b'-b)+Q*(c'-c))-Q*(2*(R*(b'-b))+3*(c'-c)) := by grind
      _ = 0 := by simp [hW, hJ']
  have hd : b'-b = 0 := by
    rcases Int.mul_eq_zero.mp hzero with h | h
    · omega
    · exact h
  constructor
  · omega
  · simp [hd] at hJ'
    omega

#print axioms recover

theorem secondPositionResidue (a z : Fin 3)
    (h : a.val = 1 ∨ (a.val = 2 ∧ z.val ≠ 1)) :
    let A : Int := a.val
    let Z : Int := z.val
    A*(A^2+A-1-(2*A-2)*Z) % 3 ≠ 0 := by
  revert a z
  decide +kernel

#print axioms secondPositionResidue

end SixSpineDegreeNineTwoLeafEndpoint
