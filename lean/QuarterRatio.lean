import Std
open Lean.Grind Std

namespace QuarterRatio

theorem gram_budget : 4*(18900-18450)*(960-57) > (1266^2 : Nat) := by decide
theorem gram_finish {R : Type} [CommRing R] (h g t p : R) :
    18450*h+1920*(2*h-t)-p =
      (18450*h+1920*(2*h-t)-1100*(g+h)-p)+1100*(g+h) := by grind

theorem signs : 18450 + 2*1920 - 77*160 = (9970 : Nat) := by decide

theorem pocket {R : Type} [CommRing R] (x y : R) :
    16-4*(x^2+y^2+2*x*y) = 4*(2-x-y)*(2+x+y) := by grind

theorem secant {R : Type} [CommRing R] (x : R) :
    x^4 - (4*x-3) = (x-1)^2*(x^2+2*x+3) := by grind

theorem pure_budget : 546 - 440 > (100 : Nat) := by decide

theorem mean_shift {R : Type} [CommRing R] (s c x y : R)
    (hs : s^2+c^2=1) (hx : x^2+y^2=1) :
    (s*x+c*y)^2+(s*x-c*y)^2+4*s^2 =
      2*(y^2+3*s^2-2*s^2*y^2) := by grind

theorem mixed_order {R : Type} [CommRing R] (a b p q : R) :
    (a+p)*(b+q)^2 = a*b^2+p*b^2+2*q*(a*b+p*b)+q^2*(a+p) := by grind

theorem escape_budget :
    62000 + 64*(597+500) < (8*16580 : Nat) := by decide

theorem legendre_change {R : Type} [CommRing R] (r z : R) :
    1-(1+r^2-(1+r)^2*z^2)+r^2 = (1+r)^2*z^2 := by grind

theorem circle {R : Type} [CommRing R] (u : R) :
    (1-u^2)^2+(2*u)^2 = (1+u^2)^2 := by grind

theorem split_budget : 36091220 < (37414437 : Nat) := by decide

theorem cubic_local {R : Type} [CommRing R] (x y z s t : R) :
    x*(s*x+y)*(t*x+z) = s*t*x^3+t*x^2*y+s*x^2*z+x*y*z := by grind

theorem translate_cube {R : Type} [CommRing R] (x y s : R) (hs : s^2=1) :
    (s*x+y)^3 = s*x^3+3*x^2*y+3*s*x*y^2+y^3 := by grind

theorem cubic_average {R : Type} [CommRing R] (s t : R) :
    3*s*t + t*(1-s) + s*(1-t) = s*t+s+t := by grind

theorem optimal_square {R : Type} [CommRing R] (a b c x y : R) :
    4*a*(a*x^2+b*x*y+c*y^2) =
      (2*a*x+b*y)^2+(4*a*c-b^2)*y^2 := by grind

theorem fourth_budget_lo :
    (16610:Nat)^2 < 4*60775*(596+539) := by decide
theorem fourth_budget_hi :
    4*61776*(597+515) < (16580:Nat)^2 := by decide

#print axioms cubic_local
#print axioms translate_cube
#print axioms cubic_average
#print axioms optimal_square
#print axioms fourth_budget_lo
#print axioms fourth_budget_hi

#print axioms gram_budget
#print axioms gram_finish
#print axioms signs
#print axioms pocket
#print axioms secant
#print axioms pure_budget
#print axioms mean_shift
#print axioms mixed_order
#print axioms escape_budget
#print axioms legendre_change
#print axioms circle
#print axioms split_budget
end QuarterRatio
