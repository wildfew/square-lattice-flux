import Std

open Lean.Grind Std

namespace QuarterGap

-- z²=2 in the alternating-column characteristic polynomial.
theorem separator_identity {R : Type} [CommRing R] (s d u : R) :
    4 - 2*(8-4*s*d) + 4*(s-d)^2 + 2 - 2*u =
      4*(s^2-1) + 4*(d^2-1) - 2*(u+1) := by grind

theorem separator_sign {R : Type} [CommRing R] [LE R] [LT R]
    [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
    (s d u : R) (hs : s^2 ≤ 1) (hd : d^2 ≤ 1) (hu : -1 ≤ u) :
    4 - 2*(8-4*s*d) + 4*(s-d)^2 + 2 - 2*u ≤ 0 := by
  rw [separator_identity]
  grind

theorem discriminant_identity {R : Type} [CommRing R] (s d u : R) :
    (4-2*s*d)^2 - 4*(s-d)^2 - 2 + 2*u =
      (14+2*u-4*s^2)-8*s*d-4*(1-s^2)*d^2 := by grind

-- After multiplication by 4 Q^(3/2) W³, the unretained curvature terms
-- are W times a square and 32 Q times a square.
theorem curvature_remainder {R : Type} [CommRing R] [LE R] [LT R]
    [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
    (w q a b : R) (hw : 0 ≤ w) (hq : 0 ≤ q) :
    0 ≤ w*a^2 + 32*(q*b^2) := by
  have h₁ := OrderedRing.mul_nonneg hw (OrderedRing.sq_nonneg (a := a))
  have h₂ := OrderedRing.mul_nonneg hq (OrderedRing.sq_nonneg (a := b))
  grind

theorem two_mode_separator {R : Type} [CommRing R] (s t d h : R) :
    4 - 2*(8-4*(s*d+t*h)) + 4*((s-d)^2+(t-h)^2) =
      4*(s^2+t^2+d^2+h^2-3) := by grind

#print axioms separator_identity
#print axioms separator_sign
#print axioms discriminant_identity
#print axioms curvature_remainder
#print axioms two_mode_separator

end QuarterGap
