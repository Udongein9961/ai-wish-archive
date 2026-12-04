import Lean

set_option warningAsError true

namespace SixSpineFourLeafEndpointArithmetic

def cubic (L m n : Int) : Int :=
  L*L*(47*m^4+234*m^3+307*m*m+244*m+124) +
  L*(96*m^4-4104*m^3-23976*m*m-27680*m-9440) -
  n*n*(9216*m^3+46080*m*m+73728*m+36864) -
  2496*m^3-230784*m*m-705792*m-746560

theorem centralMeanDivisibleByThree (L m w : Int)
    (hL : L % 3 = 2) (h : L*m = -6*w) : m % 3 = 0 := by
  have rhs : (-6*w) % 3 = 0 := by omega
  have hr := congrArg (fun a => a % 3) h
  change (L*m)%3=(-6*w)%3 at hr
  rw [Int.mul_emod,hL,rhs] at hr
  omega

theorem cubicNonzero (L m n : Int) (hL : L % 3 = 2) (hm : m % 3 = 0) :
    cubic L m n ≠ 0 := by
  let rest := L*L*(47*m^3+234*m^2+307*m+244) +
    L*(96*m^3-4104*m^2-23976*m-27680) -
    n*n*(9216*m^2+46080*m+73728) - 2496*m^2-230784*m-705792
  have split : cubic L m n = 124*L*L-9440*L-36864*n*n-746560 + m*rest := by
    unfold cubic rest
    grind
  let a := L / 3
  let b := m / 3
  have ha : L=3*a+2 := by unfold a; omega
  have hb : m=3*b := by unfold b; omega
  have constant : 124*L*L-9440*L-36864*n*n-746560 =
      2 + 3*(372*a*a-8944*a-12288*n*n-254982) := by
    rw [ha]
    grind
  have shift : m*rest=3*(b*rest) := by rw [hb,Int.mul_assoc]
  rw [split,constant,shift]
  omega

theorem secondPhaseDeterminant (A B K : Int) (hB : B % 4=1) (hK : K % 4=0) :
    (-40*A-157*B+61*K+1479) % 4=2 ∧ (1352*A+653*B-845*K+6441) % 4=2 := by omega

theorem thirdPhaseDeterminant (A B K : Int) :
    (-166*A-76*B+78*K+799) % 2=1 ∧ (504*A+504*B-252*K-2321) % 2=1 := by omega

theorem fourthPhaseDeterminant (A B K : Int) :
    (-72*A+45*B+51*K-4391) % 3=1 := by omega

theorem fifthPhaseDeterminant (A B K : Int) :
    (81*A+42*B-51*K+310) % 3=1 := by omega

theorem sixthPhaseDeterminant (A B K : Int) (hB : B % 12=7) (hK : K % 12=8) :
    (216*A-23*B-97*K+2645) % 12=4 := by omega

theorem reflectionForcesLastFour (A B K h f : Int)
    (hw : -5*A+B+2*K-2*h+16=0) (hq : -4*A+2*K-2*h+16=0)
    (hf : f=A+B-4+h-K) : f=4 := by omega

theorem fifthEndpointDeterminant (A B K : Int) (hA : A % 4=1) (hB : B % 4=1) (hK : K % 4=0) :
    (-606*A+573*B+21*K+4144) % 4=3 := by omega

theorem reflectionForcesLastFive (A B K h f : Int)
    (hw : -5*A+B+2*K-2*h+20=0) (hq : -4*A+2*K-2*h+20=0)
    (hf : f=A+B-5+h-K) : f=5 := by omega

theorem sixthEndpointFirstDeterminant (A B K : Int) (hB : B % 4=3) (hK : K % 4=0) :
    (216*A-23*B-97*K+3811) % 4=2 := by omega

theorem sixthEndpointSecondDeterminant (A B K : Int) :
    (120*A+471*B-183*K-5827) % 3=2 := by omega

theorem sixthEndpointFirstCentralSum (A B K dh dz : Int)
    (hB : B % 4=3) (hK : K % 4=0)
    (h₁ : (-179*A+851*B-220*K-17351)*dh+299*(A-B)*dz=0)
    (h₂ : (104*A+167*B-111*K-1203)*dh+64*(A-B)*dz=0) : dh=0 := by
  have he : (-197*(216*A-23*B-97*K+3811))*dh=0 := by grind
  have hr := sixthEndpointFirstDeterminant A B K hB hK
  have hne : -197*(216*A-23*B-97*K+3811) ≠ 0 := by omega
  exact (Int.mul_eq_zero.mp he).resolve_left hne

theorem sixthEndpointSecondCentralSum (A B K dh dz : Int)
    (h₁ : (157*A+83*B-100*K+1113)*dh+11*(A-B)*dz=0)
    (h₂ : (4056*A+1959*B-2535*K+31789)*dh+288*(A-B)*dz=0) : dh=0 := by
  have he : (5*(120*A+471*B-183*K-5827))*dh=0 := by grind
  have hr := sixthEndpointSecondDeterminant A B K
  have hne : 5*(120*A+471*B-183*K-5827) ≠ 0 := by omega
  exact (Int.mul_eq_zero.mp he).resolve_left hne

theorem reflectionForcesLastSix (A B K h f : Int)
    (hw : -5*A+B+2*K-2*h+24=0) (hq : -4*A+2*K-2*h+24=0)
    (hf : f=A+B-6+h-K) : f=6 := by omega

#print axioms centralMeanDivisibleByThree
#print axioms cubicNonzero
#print axioms secondPhaseDeterminant
#print axioms thirdPhaseDeterminant
#print axioms fourthPhaseDeterminant
#print axioms fifthPhaseDeterminant
#print axioms sixthPhaseDeterminant
#print axioms reflectionForcesLastFour
#print axioms fifthEndpointDeterminant
#print axioms reflectionForcesLastFive
#print axioms sixthEndpointFirstDeterminant
#print axioms sixthEndpointSecondDeterminant
#print axioms sixthEndpointFirstCentralSum
#print axioms sixthEndpointSecondCentralSum
#print axioms reflectionForcesLastSix

end SixSpineFourLeafEndpointArithmetic
