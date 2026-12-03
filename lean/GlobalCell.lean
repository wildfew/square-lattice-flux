import Std

open Lean.Grind Std

namespace GlobalCell

def metric {R : Type} [CommRing R] (x y h : R) : R :=
  x^2 + y^2 + 2*h*x*y

theorem metric_squares {R : Type} [CommRing R] (x y h : R) :
    metric x y h = (x+h*y)^2 + (1-h^2)*y^2 := by
  unfold metric
  grind

theorem metric_nonnegative {R : Type} [CommRing R] [LE R] [LT R]
    [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
    (x y h : R) (hh : h^2 ≤ 1) : 0 ≤ metric x y h := by
  rw [metric_squares]
  have pos : 0 ≤ 1-h^2 := by grind
  have h₁ := OrderedRing.sq_nonneg (a := x+h*y)
  have h₂ := OrderedRing.mul_nonneg pos (OrderedRing.sq_nonneg (a := y))
  grind

theorem metric_interpolation {R : Type} [CommRing R] (x y u v h t : R) :
    (1-t)*metric x y h + t*metric u v h
      - metric ((1-t)*x+t*u) ((1-t)*y+t*v) h =
      t*(1-t)*metric (x-u) (y-v) h := by
  unfold metric
  grind

-- Cross multiplication of the two certified continuum bounds and 8082/10^6.
theorem margin :
    13743058039297 * 10344205394116608 * 1000000
      + 8082 * 5050881540096 * 10344205394116608
      < (28229392836176335 * 5050881540096 * 1000000 : Nat) := by decide

theorem secondMargin :
    1719742893539 * 10344205394116608 * 1000000
      + 5135 * 631360192512 * 10344205394116608
      < (28229392836176335 * 631360192512 * 1000000 : Nat) := by decide

-- With a²=V and b²=Q/2 this is V + 125000 Q - 1000 sqrt(VQ/2).
theorem penalty_square {R : Type} [CommRing R] (a b : R) :
    a^2 + 250000*b^2 - 1000*a*b = (a-500*b)^2 := by grind

#print axioms metric_squares
#print axioms metric_nonnegative
#print axioms metric_interpolation
#print axioms margin
#print axioms secondMargin
#print axioms penalty_square

end GlobalCell

