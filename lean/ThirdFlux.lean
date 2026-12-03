import Std
open Lean.Grind Std

namespace ThirdFlux

theorem cubic_contact {R : Type} [CommRing R] (x y : R) :
    (x-y)*(x^2+x*y+y^2-6) = (x^3-6*x)-(y^3-6*y) := by grind

theorem endpoint {R : Type} [CommRing R] (x : R) :
    x^3-6*x-4 = (x+2)*(x^2-2*x-2) := by grind

theorem radical_change {R : Type} [CommRing R] (m v : R) (h : m^2 = 6-3*v^2) :
    (m+v)^3-6*(m+v) = 12*v-8*v^3 := by grind

theorem active_remainder {R : Type} [CommRing R] (y a u d : R) :
    d^3*(u+y-a)-((y-a)*d+(d-6*y*(y-a))*u)*(u^2+3*y*u+d)^2 =
    -u^2*((y-a)*d*(u^2+6*y*u+9*y^2+2*d) +
      (d-6*y*(y-a))*(u*(u^2+6*y*u+9*y^2+2*d)+6*y*d)) := by grind

theorem q3_mean {R : Type} [CommRing R] (x b d : R) :
    3+6*x+4*b+2*(1-d) = -(2*x+1)+2*(3+4*x+2*b)-2*d := by grind

theorem slope_cancel {R : Type} [CommRing R] (b x h d : R) :
    4*b*(2*x+1)+4*b*(-(2*x+1)+4*h-2*d) = 16*b*h-8*b*d := by grind

theorem edge_budget : 5*(230+2*128)+3*772 ≤ (5*950 : Nat) := by decide
theorem local_budget : 4*54*8+9*378 ≤ (4*1285 : Nat) := by decide
theorem strip_budget : 9*378 ≤ (4*851 : Nat) := by decide

theorem finish {R : Type} [CommRing R] (h d z m : R) :
    6457*d-12916*h-(950*z+1285*h+851*d)-m =
    (5606*d-15201*h-950*z-m)+1000*h := by grind

theorem conjugate_wells {R : Type} [CommRing R] (s : R) (h : s^2+s+1=0) :
    s^3 = 1 := by grind

#print axioms cubic_contact
#print axioms endpoint
#print axioms radical_change
#print axioms active_remainder
#print axioms q3_mean
#print axioms slope_cancel
#print axioms edge_budget
#print axioms local_budget
#print axioms strip_budget
#print axioms finish
#print axioms conjugate_wells
end ThirdFlux
