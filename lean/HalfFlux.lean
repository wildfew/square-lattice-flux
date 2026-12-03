import Std

open Lean.Grind Std

namespace HalfFlux

-- The polynomial after clearing the positive denominators at s <= 1/5.
theorem kernel_remainder {R : Type} [CommRing R] (s : R) :
    (1+5*s)*(1-5*s+2*s^2) - (1-5*s)*(1-s)^2*(1+s)*(1+3*s)^2 =
    s^3*(34-67*s-24*s^2+45*s^3) := by grind

theorem kernel_sign {R : Type} [CommRing R] (s : R) :
    25*(34-67*s-24*s^2+45*s^3) =
      491+(1-5*s)*(359+120*s)+1125*s^3 := by grind

theorem layer_series {R : Type} [CommRing R] (s : R) :
    (1-s)^2 - s*(3-s) = 1-5*s+2*s^2 := by grind

theorem inverse_estimate {R : Type} [CommRing R] (s : R) :
    (1+2*s)^2 - (1+4*s) = 4*s^2 := by grind

theorem reflection_budget {R : Type} [CommRing R]
    (g left right t d dl dr seam : R)
    (h : dl+dr = 2*(d-seam)) :
    (left+t*dl)+(right+t*dr)-2*(g+t*d) =
      left+right-2*g-2*t*seam := by grind

theorem transverse_cost {R : Type} [CommRing R]
    (x y u v : R) (a : x^2+y^2=1) (b : u^2+v^2=1) :
    2*((x+u)^2+(y+v)^2) = 4*(1+x*u+y*v) := by grind

theorem graph_scalar {R : Type} [CommRing R] (x y u v : R) :
    (1+x^2+y^2)*(1+u^2+v^2) -
      ((1+x*u+y*v)^2+(x*v-y*u)^2) = (x-u)^2+(y-v)^2 := by grind

theorem strip_three {R : Type} [CommRing R] (a b c d : R) :
    (a+b)-(b+c)+(c+d) = a+d := by grind

theorem primitive_numerator {R : Type} [CommRing R] (x : R) :
    (x^2-4)*(1+x^2)^2-2*(1-x^2)+6*(1+x^2) = x^2*(1-x^2)^2 := by grind

theorem moment_four {R : Type} [CommRing R] (d : R) :
    8*d = 4*(2*d) := by grind

-- Clearing denominators in the comparison with 1/400.
theorem constant_at_lower_pi :
    4*400*(9*223-28*71) > (15*9*223 : Nat) := by decide

theorem archimedes_scale : 5*4^2 < (9^2 : Nat) := by decide

theorem constant_slack {R : Type} [CommRing R] (p r : R) :
    71*4*(400*(9*p-28)-15*r*p) =
      295 + 14265*(71*p-223) + 71*15*p*(9-4*r) := by grind

#print axioms kernel_remainder
#print axioms kernel_sign
#print axioms layer_series
#print axioms inverse_estimate
#print axioms reflection_budget
#print axioms transverse_cost
#print axioms graph_scalar
#print axioms strip_three
#print axioms primitive_numerator
#print axioms moment_four
#print axioms constant_at_lower_pi
#print axioms archimedes_scale
#print axioms constant_slack

end HalfFlux
