# Cross-checks for the one-third theorems

The [bulk proof](third.md) and the [finite-volume proof](transfer.md) specify the mathematical assumptions. This note gives alternative calculations for the most sensitive finite steps and tracks which facts still depend on analysis. All implementations belong to this project. The new programs use the Python standard library and do not import the original checkers. They share the stated theorem, polynomial coefficients and, where applicable, the supplied Gram data.

## 1. Reconstruct the Gram identities before grouping symmetries

The [primary](../tools/verify_third.py) and [second](../tools/audit_third.py) programs already reconstruct both identities. The [third program](../tools/third_current_review.py) reads the integer matrices and treats a closed path as the signed number of traversals of each positive edge. Its character is the product of the link variables raised to those signed counts. This avoids choosing a gauge or a spanning surface.

* On the marked strip retain the six face exponents and the independent closing phase. Expand the squared trinomial in each local penalty directly. The scaled target has 57 nonzero oriented coefficients including the constant.
* For the short identity expand $H^iRT^jR$ in that order, with $R=H^3-6H-T$. Split a word into two paths from the same origin to the same endpoint and subtract their currents. No walk has more than twelve unit steps, so every vertex of a closed walk lies within distance six from the origin. Base 32 uniquely encodes the signed counts of magnitude at most twelve. Apply the eight square symmetries to the Gram side explicitly and identify translates only. The target has 1,033 nonzero coefficients in this representation. The 110 classes in the earlier comparison use more identifications. Each test compares the union of both supports, including cancellations.
* The two reference phases impose equality of the three coefficient sums modulo three in each basis row. The program verifies these constraints, reconstructs the forms, and computes all leading principal minors by fraction-free elimination. The strip dimension is 24 and the other dimensions are 47, 46, 37, 28, 28, 18, 19, 13 and 4. All pivots are positive. A one-unit increase of the first diagonal in either family preserves positivity and breaks its identity. Both alterations were detected.

These checks prove the finite equalities for the stated matrices. Identifying the correct signed target and applying it to the spectral trace remain mathematical steps.

## 2. Clear the full paired quintic before cancelling a contact

The [alternate check](../tools/third_quintic_review.py) starts with the two interpolants in (3), before the simplified division formulas. Set $W=6-3v^2$, $m=\sqrt W$, $y=m+v$, $w=m-v$ and $t=12v-8v^3$. For $|v|\le0.36603$,
$$
 P(x)-t=(x-y)(x+w)(x+2v).
$$
Both derivatives $P'(y),P'(w)$ are positive. Multiply the proposed right side minus the left side of (3) by their cubed product and a positive integer clearing the remaining denominators. In the ring with $m^2=W$, long division twice has zero remainder at $x=-2v$ on the inactive branch and at $x=y$ on the active branch. The discarded square is nonnegative, including at contact.

Each quotient has the form $A+mB$. Starting from $u_0=5/2$, iterate $u_{j+1}=(u_j+W/u_j)/2$ three times. Then $W/u_3\le m\le u_3$ by the arithmetic-geometric mean inequality. Check both endpoints after clearing positive denominators. Affinity in $a$ allows testing just its two endpoints on each enlarged rectangle specified in the bulk proof. A homogeneous change of variables followed by midpoint subdivision gives strictly positive Bernstein coefficients on all leaves. The eight tests terminate at depth at most four. This calculation does not use the original binomial approximation of the radical.

## 3. Recompute the long returns

The [series program](../tools/third_series_review.py) writes $y(t)=\sqrt6\,Y(t/(6\sqrt6))$. Since $Y^3-Y=s$ and $Y(0)=1$, convolution determines each next coefficient with divisor two. Form $Y^2$ by ordinary multiplication and differentiate the combinations in §4 of the bulk proof. Only the infinite tail uses the differential-equation majorant of that proof.

For a fixed core of length $j>0$, an alternative closed formula for the multiplicity is
$$
 L_{nj}=\binom n{(n-j)/2}3^{(n-j)/2}
$$
when $n\ge j$ and the parity agrees, and zero otherwise. To derive it, let $u=x(1+3u^2)$ be the formal solution with zero constant term. The tree recurrence gives $\sum_n p_n(l)x^n=P_0 u^l$ with $P_0=(1-4xu)^{-1}$. Summing the allowed conjugating tails gives
$$
 \sum_n L_{nj}x^n=P_0u^j\frac{1-u^2}{1-3u^2}
 =\frac{x}{j}\frac{d}{dx}u^j .
$$
Lagrange inversion gives the formula above. The program computes $P_0$ by Catalan coefficients. Through length 14 it sums absolute winding by scanning each row between consecutive vertical crossings. Its squared area sums are $8,96,1536,18240,214824,2376864$. The remaining core lengths use the perimeter bound of the bulk proof.

Through order 146 both slope endpoints and both endpoints of a width-$10^{-36}$ enclosure of $\sqrt6$ pass the sign tests and all five budgets $(230,128,772,54,378)$ in millionths. The tail estimates and the reduction from actual returns to these budgets are shared analytic inputs.

## 4. From the projected current to the optimal gain

In [Theorem 6](transfer.md), preserving both background cycles permits a translation through one column precisely when $3\mid N$ and through one row precisely when $3\mid M$. The reduction to this translation subgroup uses localization and convexity modulo gradients. When $M=3a$ and $N=3k+r$ with $r=1,2$, the remaining two coordinates are mean-zero column phases.

The vertical Fourier selection retains the difference $K_{r,k}-K_{3-r,k+1}$. The minus sign comes from the negative frequency of the second sine. The horizontal Gaussian average supplies a second $k^{-1/2}$ and cancels the factor $D(0)^{-1/2}$. The per-site normalization divides by three. Finally $\sum_{j=0}^2\sin^2(\beta+2\pi rj/3)=3/2$, and minimizing the quadratic energy divides the squared norm by $2\kappa_3$. This gives $3C_r^2/(4\kappa_3)$. The transfer appendix proves $\kappa_3\ge9/4000$ and a uniform relative $O(k^{-1})$ remainder. Comparing at optimal uniform twists for one inequality and at the unrestricted minimizer's background twists for the other is essential.

The [76-digit diagnostic](../tools/third_gain_review.py) computes the lowest root of the deformed characteristic polynomial directly at three trial points. With $d_j$ the column increment, $b_j=2\cos(v+2\pi j/3+d_j)$, it solves
$$
 \prod_{j=0}^2(z-b_j)-\sum_{j=0}^2(z-b_j)-2\cos u=0.
$$
It uses $(a,\alpha,\beta)=(k+2,\pi,\pi/3)$ and $(k/2+1,0.31,0.73)$ for each of $k=8,18,36$ and both residues. The trial direction is the negative leading current divided by the approximate curvature $0.087569967$. At $k=36$ the four trial gains divided by their predicted leading terms lie between $1.0302$ and $1.0486$. The [run log](../verification/v10-replay.txt) includes the smaller sizes and finite-difference curvatures. These fixed-twist trials check signs and scales. They neither optimize all links nor certify a threshold size.
