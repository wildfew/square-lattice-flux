import Std

open Lean.Grind Std

namespace GlobalSOS

-- Formal commutative symbols for a single pair of spectral values.
theorem hermite {R : Type} [CommRing R] (t q c b : R) :
    (q+t)^2*(c+b*(q-2*t)) =
    2*t^2*(c-b*t)+c*(q^2-t^2)+b*q^3+(2*t*c-3*t^2*b)*q := by grind

theorem residual_moment {R : Type} [CommRing R] (q v : R) :
    (q^2-12-v)^2 =
    q^4-24*q^2+148-2*q^2*v+24*v+(v^2-4) := by grind

theorem shifted_moment {R : Type} [CommRing R] (q v : R) :
    v*(q^2-12-v)^2 =
    q^4*v-24*q^2*v+144*v-8*q^2+96+(24-2*q^2)*(v^2-4)+v^3 := by grind

theorem outer_cross {R : Type} [CommRing R] (a b : R) :
    a^2+b^2-2*a*b = (a-b)^2 := by grind

theorem strip_split {R : Type} [CommRing R] (b h t d : R) :
    -4*b*(6*h+4*t-2*d) = -56*b*h+16*b*(2*h-t)+8*b*d := by grind

theorem absorb {R : Type} [CommRing R] (x y : R) :
    600*(600*x^2+903*y^2-1266*x*y) =
      (600*x-633*y)^2+141111*y^2 := by grind

theorem gram_entry {R : Type} [CommRing R] (x y u v s t : R) :
    (x-s*u)*(y-t*v) = x*y-t*x*v-s*u*y+s*t*u*v := by grind

theorem open_column {R : Type} [CommRing R] (q : R) :
    (q-4)^3 = (q-4)^2*(q+4)-8*(q-4)^2 := by grind

theorem completion {R : Type} [CommRing R] (x t : R) :
    3*x^2-6000*t*x+3000000*t^2 = 3*(x-1000*t)^2 := by grind

theorem cos_budget : 16*120 = (1920 : Nat) := by decide
theorem strip_budget : 4*600*903 > (1266^2 : Nat) := by decide
theorem normalization : 100*8^3 = (51200 : Nat) := by decide
theorem winding_budget :
    2*11*(2+320+2*12^3+160*12) < (7*100000 : Nat) := by decide
theorem transfer_budget : 480*8192^2 < (10^12 : Nat) := by decide
theorem current_tail : 22*128*11^128 < (12^128 : Nat) := by decide
theorem checker_tail : 46*128 < (2^128 : Nat) := by decide
theorem total_gain : 1500*4*9*10 = (540000 : Nat) := by decide
theorem coefficient : 500*2000 = (10^6 : Nat) := by decide

#print axioms hermite
#print axioms residual_moment
#print axioms shifted_moment
#print axioms outer_cross
#print axioms strip_split
#print axioms absorb
#print axioms gram_entry
#print axioms open_column
#print axioms completion
#print axioms cos_budget
#print axioms strip_budget
#print axioms normalization
#print axioms winding_budget
#print axioms transfer_budget
#print axioms current_tail
#print axioms checker_tail
#print axioms total_gain
#print axioms coefficient

end GlobalSOS
