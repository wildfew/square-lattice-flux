import Std

open Lean.Grind Std
namespace LocalCertificate

-- A correction on a reflected block. Variables stand for spatial averages.
theorem absorb_boundary {R : Type} [CommRing R]
    (f d b correction t s : R) (h : b = f - t*d + correction) :
    f - s*d = b + ((t-s)*d - correction) := by grind

-- A real two-component instance of the matrix added away from the wells.
theorem transverse {R : Type} [CommRing R] (x y u v : R) :
    (x^2+y^2)*(u^2+v^2) - (x*u+y*v)^2 = (x*v-y*u)^2 := by grind

-- The difference between the local identity and a pointwise square is
-- a telescoping term. Summing over all translates on a periodic array kills it.
theorem easy_axis {R : Type} [CommRing R] (a b c : R) :
    2*(a-b)^2 - (a-c)^2 + b^2 - (a-b+c)^2 =
    (2*b^2-2*a*b) - (2*c^2-2*b*c) := by grind

theorem easy_sign {R : Type} [CommRing R] (a b c : R) :
    2*(a-b)^2 - (a-c)^2 + 2*(1-b^2)
      - ((1+a)*(1-b)*(1+c)+(1-a)*(1+b)*(1-c)) =
    (a^2-2*a*b) - (c^2-2*b*c) := by grind

theorem on_circle {R : Type} [CommRing R] (a b : R)
    (h : a^2 + b^2 = 1) :
    a^2 + (1+b)^2 = 2*(1+b) := by grind

theorem sharp_ratio {R : Type} [CommRing R] (g b c k : R) :
    4*g+b-k*c - (1-2*k)*(4*g+b) = k*(2*g+(6*g+2*b-c)) := by grind

theorem ordered_side {R : Type} [CommRing R] (g b c k : R) :
    2*(4*g+b-k*c)+8*(2*k-1) = 2*g+(6*g+2*b-c)+(2*k-1)*(8-c) := by grind

theorem sparse_saturation {R : Type} [CommRing R] (b k : R) :
    b - k*(2*b) = (1-2*k)*b := by grind

#print axioms absorb_boundary
#print axioms transverse
#print axioms easy_axis
#print axioms easy_sign
#print axioms on_circle
#print axioms sharp_ratio
#print axioms ordered_side
#print axioms sparse_saturation
end LocalCertificate
