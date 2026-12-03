# Reusing the argument

## Decide which theorem applies

For a finite-range energy start with the local polynomial, the finite set of constant reference values and the proposed defect. Check zero sets and angular Hessians of the defect on a single patch. Establish comparability with the onsite polynomial plus chord differences in [Theorem 1](local.md). A global symmetry can be imposed on the local representative by averaging the density over the finite reflection group if this leaves its translation mean unchanged.

For a spectral energy choose a chemical potential in the **target** gap. First test that the reference density of states gives no mass near it. Then bound the spectral mass of an arbitrary competitor there. A convenient sufficient condition is a real polynomial $P$, a bounded transport operator $T$ and a residual $R=P(H)-T$ with
$$
 |P(x)|\ge\|T\|+\delta\quad\text{near }\mu,\qquad
 \tau R^2\le B\langle d\rangle .
$$
On a normalized eigenvector in this interval the norm of $R$ is at least $\delta$. Summing gives the required bound $B\langle d\rangle/\delta^2$. Check the constant-field derivative at every reference state. A nonzero derivative allows a perturbation whose energy decreases linearly at quadratic defect cost.

## When the reference is gapless

The [half-filled comparison](half.md) uses a positive integral of log-determinant differences. The essential question for a new model is whether every frequency can be compared to a single common reference. A reflection across a matching yields a nonnegative graph determinant loss. To obtain a uniform relative constant, control the transverse mismatch at a cut of maximal defect, then maximize the log determinant with the total defect added at a trial coefficient. The comparison can be integrated against other positive weights. The thermal application uses a discrete set of frequencies.

A signed or uncontrolled discarded integral would invalidate the one-sided reduction. In the square-lattice example the [uniform cusp](dirac.md) also rules out any fixed Laurent approximation to the entire energy with error bounded by the quadratic defect. The smooth upper frequency range still admits local certificates by Theorem 1.

## Construct a finite test

The [spectral theorem](spectral.md) gives a convergent route by smoothing and centering Chebyshev moments. Its support can be large. The two magnetic applications instead interpolate at all reference roots with double contact. For a monomial $x^it^j$ multiplying the squared scalar residual, the operator term is $\tau H^iR T^jR$. Recheck this order whenever there is a mixed power. The sign of the multiplier can matter even when its square-residual factor is nonnegative.

Represent a face character by a finite integer map from plaquette coordinates to winding numbers. Multiplication adds maps and conjugation negates them. Translation is removed by moving the support to a common anchor. Additional symmetry reductions must be justified by the target average. A local strip inequality required at a single position can only use transformations preserving that inequality. The extra variable in the [one-third strip estimate](third.md) is an independent unit phase.

## Supply a different local target to the search code

The optional NumPy routines in [build_third.py](../tools/build_third.py) operate on a list of blocks and a finite coefficient dictionary. The problem-specific functions are imported from [verify_third.py](../tools/verify_third.py).

1. Define a deterministic list of characters for each block. For paths, each list must have a common endpoint. Build a square table whose entry $(i,j)$ labels the symmetry class of the difference of characters $i,j$.
2. Give each character its two coordinates of evaluation at the conjugate cubic wells. The current reduction uses $(1,0),(0,1),(-1,-1)$. For different wells replace the evaluation table and the rational basis of its kernel together. The quarter implementation uses a different reduction in [build_global_sos.py](../tools/build_global_sos.py).
3. Expand the proposed nonnegative difference as an exact dictionary mapping the same classes to rational coefficients. Missing frequencies diagnose an insufficient basis or a normalization error. Each Gram entry contributes by the outer product of its two reduced rows. A symmetric off-diagonal entry contributes twice in the real cosine convention.
4. A numerical search can locate a matrix in the interior after the forced null directions are removed. Round and correct the remaining coefficient discrepancy by rational linear elimination. If the corrected matrix loses positivity, increase precision, change the basis or revisit the analytic budget. Failure to find an interior point cannot establish a negative energy difference.
5. Store positive denominators and integer lower triangles. Check every coefficient again using exact arithmetic and an independently derived path expansion. Test both a one-unit coefficient change and a negative diagonal. Retain the search and the proof checker as separate entry points.

For finite-volume conclusions check rank stability, the gap at the chosen density, the torus translation subgroup and the curvature on the complement of gradients. The finite-size decision can require a band-edge asymptotic even after a positive plane margin is known. See [Theorem 5 and the column calculation](transfer.md).

## Reading the data

[One-third matrices](../verification/third-gram.json) have two sections, edge and short. Each has one common denominator and an ordered list of triangular blocks. [One-quarter matrices](../verification/global-gram.json) have a single section. The [eight-step matrices](../verification/quarter-eight.json) use the same format with fourteen blocks. Their integer scaling includes the normalization in the corresponding quarter target. The proof appendices specify the path order. The [replay command](../tools/replay.py) needs only Python's standard library unless optional diagnostic flags are supplied.
