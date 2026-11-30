import Lean

set_option warningAsError true

namespace SixSpineHighParityArithmetic

def q (T K h w x z : Int) : Int :=
  -10*K*h+K*z*z-2*T*h+11*h*h+14*h-4*w*x-4*w*z+3*x*x+4*x*z+2*z*z

def v (T K h w x z : Int) : Int :=
  -488*K*h+128*T*h+556*h*h-192*h-168*w*x-144*w*z+164*x*x+96*x*z+180*z*z

def d (T K h w x z : Int) : Int :=
  52*K*h-64*T*h+2*h*h-64*h-76*w*x+16*w*z+22*x*x-32*x*z-62*z*z

def combine (T K h w x z : Int) : Int :=
  40*q T K h w x z-v T K h w x z+2*d T K h w x z

theorem even_combination_difference (T K h h' w x x' z z' : Int)
    (hz : z'*z'-z*z=4*(h'-h)) :
    combine T K h' w x' z'-combine T K h w x z =
      16*((h'-h)*(22*K-21*T-17-7*(h+h'))-w*(9*(x'-x)-(z'-z))) := by
  unfold combine q v d
  grind

theorem modulus_four_difference (h h' E w b : Int)
    (hE : E%2=1) (hw : w%2=0) (hb : b%2=0)
    (heq : (h'-h)*E=w*b) :
    (h'-h)%4=0 := by
  have hw' : w=2*(w/2) := by omega
  have hb' : b=2*(b/2) := by omega
  have hmul : w*b=4*((w/2)*(b/2)) := by grind
  have hmod : ((h'-h)*E)%4=0 := by rw [heq,hmul]; omega
  rw [Int.mul_emod] at hmod
  have hcases : E%4=1 ∨ E%4=3 := by omega
  rcases hcases with h1 | h3
  · rw [h1] at hmod
    omega
  · rw [h3] at hmod
    omega

theorem balanced_has_no_collision (T K h h' : Int)
    (hT : T%2=0) (hh : h%2=0) (hh' : h'%2=0)
    (heq : (h'-h)*(22*K-21*T-17-7*(h+h'))=0) : h'=h := by
  rcases Int.mul_eq_zero.mp heq with hzero | hzero
  · omega
  · omega

theorem different_fourth_root_types (s s' t t' : Int)
    (hs : s'%4=0) (ht : t%16=0) (ht' : t'%16=0)
    (hL : 20-8*s = -12-24*s') (hQ : t+2*s=t'+2*s') : False := by
  omega

def oddD (T K h w x z : Int) : Int :=
  1196*K*K-1456*K*T-56*K+1880*T*T+11603*T+819*w*w+37042
  -3172*K*h+832*T*h+3614*h*h+32*h-1092*w*x-936*w*z
  +1066*x*x+624*x*z+1170*z*z

def variance (T K h w x z : Int) : Int :=
  184*K*K-224*K*T+336*K+121*T*T-1092*T+126*w*w+7380 + v T K h w x z

theorem odd_combination (T K h w x z : Int) :
    2*oddD T K h w x z-13*variance T K h w x z =
      2560*h-4480*K+2187*T*T+37402*T-21856 := by
  unfold oddD variance v
  grind

theorem no_five_leaf_defect (z z' k : Int)
    (hpar : z%2=0) (hmod : z%4=z'%4)
    (hEq : z'*z'-z*z = -2*k) (hk : 0 ≤ k ∧ k ≤ 5) : k=0 := by
  have hl : z'-z=4*((z'-z)/4) := by omega
  have hr : z'+z=4*((z'+z)/4) := by omega
  have hsquare : z'*z'-z*z=16*(((z'-z)/4)*((z'+z)/4)) := by
    calc
      _ = (z'-z)*(z'+z) := by grind
      _ = (4*((z'-z)/4))*(z'+z) := congrArg (fun n : Int => n*(z'+z)) hl
      _ = (4*((z'-z)/4))*(4*((z'+z)/4)) := congrArg (fun n : Int => (4*((z'-z)/4))*n) hr
      _ = _ := by grind
  omega

theorem weighted_seventh_leaf_difference (δ k r L : Int)
    (hδ : -2 ≤ δ ∧ δ ≤ 1) (hk : k%2=0) (hr : r%4=0)
    (hneq : k*r*L ≠ 0) (hEq : k*r*L = -4*δ) : δ = -2 := by
  have hk' : k=2*(k/2) := by omega
  have hr' : r=4*(r/4) := by omega
  have hdiv : k*r*L=8*((k/2)*(r/4)*L) := by grind
  omega

theorem seventh_leaf_at_second_site (s h : Int)
    (hh : h=34) (hEq : -75*s+56*h-179 = 1) : False := by omega

#print axioms even_combination_difference
#print axioms modulus_four_difference
#print axioms balanced_has_no_collision
#print axioms different_fourth_root_types
#print axioms odd_combination
#print axioms no_five_leaf_defect
#print axioms weighted_seventh_leaf_difference
#print axioms seventh_leaf_at_second_site

end SixSpineHighParityArithmetic
