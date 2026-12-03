import Std

open Lean.Grind Std

namespace TenStep

theorem tree_factor {R : Type} [CommRing R] (a b c o u : R)
    (ho : o*u = 1) :
    (a*c-u^2)*(1+b*o) =
      u*(a*(1+c*o)-u*(1+a*o))*(1+b*o) := by grind

theorem five_faces {R : Type} [CommRing R] (a b c d e : R) :
    e*(1+a*b)*(1+c*d) - e - e*a*b - e*c*d = e*a*b*c*d := by grind

theorem diagonal_gap {R : Type} [CommRing R] (a b : R) :
    2*(1-a*b) - (2-a^2-b^2) = (a-b)^2 := by grind

theorem knight_gap {R : Type} [CommRing R] (a b : R) :
    (2+a+b) - ((2*a^2-1)*(1+b)+(2*b^2-1)*(1+a)) =
    2*((1-a^2)*(1+b)+(1-b^2)*(1+a)) := by grind

theorem mixed_slack {R : Type} [CommRing R] (u v : R) :
    80*u^2+40*v^2-40*2*u*v = 40*((u-v)^2+u^2) := by grind

theorem rectangle_square {R : Type} [CommRing R] (d z : R) :
    (80*d+40*z)^2-40^2*(8*d*z) = (80*d-40*z)^2 := by grind

theorem four_supports {R : Type} [CommRing R] (g h p q d t l s : R) :
    55*(16*g+32*p+16*q) + 65*(32*h+32*p+32*q+16*d+32*l-8*s) +
    70*(96*h-16*d+32*t+16*l) + 77*(32*h+16*l+16*q-8*s) =
    11264*h+880*g+3840*p+4192*q-80*d+2240*t+4432*l-1136*s := by grind

theorem odd_terms :
    2*(320+48+80+160+160+80+160) = (2016 : Nat) := by decide
theorem even_terms :
    1096 + 640 + 160 + 80 + 40 = (2016 : Nat) := by decide
theorem left_cut : 16*(16150-77*209) ≥ (16+209+160 : Nat) := by decide
theorem right_cut :
    16*(16150+76*2071) ≥ (16*43*4032+16+2071+160 : Nat) := by decide
theorem ratio_break :
    2*(24608-16150)+8912+2 = (3*8610 : Nat) := by decide
theorem small_cosine :
    11264*53*728+8912*728+34073*100*53 < (16148*53*728 : Nat) := by decide

#print axioms tree_factor
#print axioms five_faces
#print axioms diagonal_gap
#print axioms knight_gap
#print axioms mixed_slack
#print axioms rectangle_square
#print axioms four_supports
#print axioms odd_terms
#print axioms even_terms
#print axioms left_cut
#print axioms right_cut
#print axioms ratio_break
#print axioms small_cosine

end TenStep
