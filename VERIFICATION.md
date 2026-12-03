# What has been checked

The [combined run](verification/v12-replay.txt) was produced in the repository root on Windows with Python 3.10.9, NumPy 1.23.1 for the optional diagnostics and Lean 4.36.0. All 36 subprocesses, including the Lean version query, returned zero. The five Lean files produced 68 axiom reports. The actual local command was

~~~powershell
D:/vnpy/python.exe -B -S tools/replay.py --lean ../tmp/lean-4.36.0-windows/bin/lean.exe --numerical
~~~

On another machine, use Python 3.10 or later and the Lean executable named by the [toolchain file](lean-toolchain). The core replay uses only the Python standard library.

~~~sh
python -B -S tools/replay.py
python -B -S tools/build_panel.py --check
~~~

## Manuscript revision

The revised manuscript states the finite quarter-filling classification before presenting its proof inputs. The stated side-length condition in Theorem 9 is the one used in the reflection proof. The growing-box estimate in §7 follows by periodizing the bonds, averaging over twists and bounding the seams in trace norm.

The full replay was rerun with Lean 4.36.0 and the numerical diagnostics. All 36 subprocesses passed. The quarter-filling band-energy diagnostic passed separately. The Markdown links, theorem anchors and mathematical expressions in the main text and primary proof appendices were checked after editing.

## Manuscript and bibliography in the original v12 release

The [main paper](PAPER.md) and the [open problems](OPEN_PROBLEMS.md) share one [numbered bibliography](PAPER.md#references). A local Markdown rendering check found all twenty first citations in ascending order, one repeated citation and twenty corresponding anchors. The [BibTeX records](references.bib) agree with the reference list on author order, title, year, publication data and identifiers. The local rendering check used Mistune 3.0.1 and Beautiful Soup. It is separate from the mathematical replay.

The checks against v11 compared the opening statement and any immediately following display of each of the twelve theorems. The proof programs, earlier computational records, integer data, figures and Lean sources match the prior package byte for byte. The offline panel generator changed to use English labels and link the new material. No claim of independent peer review follows from these checks.

## Quarter-filling bulk ratio

Run the quarter-specific computations with the following command. The [combined log](verification/v12-replay.txt) includes these computations, the negative controls and the other applications.

~~~sh
python -B -S tools/replay.py --only-ratio
~~~

* [The eight-step checker](tools/verify_quarter_eight.py) uses a new bivariate multiplier and computes mixed residual moments. The [second checker](tools/audit_quarter_eight.py) reverses the words and switches gauge. Both match 2,629 classes and verify fourteen positive blocks of the [certificate](verification/quarter-eight.json). The seven-step proof supplies the spectral reduction and the long-return estimates. Its weaker constant still suffices for the old finite-size conclusions.
* [Angular comparison](tools/verify_sharp_response.py) retains the zero of the difference at $(\pi,\pi)$ exactly. [Mixed derivatives](tools/verify_quarter_mixed.py) use marked walks through length 254 and two independent Cauchy radii for the tail. [The upper test](tools/verify_detuned.py) computes the mean of a degree-370 trial polynomial by dyadic walks with a norm error bound. It makes no gap assumption on the trial field.
* The [optional diagnostic](tools/check_quarter_detuning.py) uses singular values and angular meshes for a nearby family with rational mean flux in units of $2\pi$. The [proof](research/quarter-ratio.md) relies on the polynomial test for its strict global upper bound.
* [QuarterRatio.lean](lean/QuarterRatio.lean) checks eighteen selected identities and scalar budgets. The analytic parts include spectral pairing, the pocket estimate, the angular tail, the Legendre minorant, operator rounding bounds, localization of minimizing sequences and the period-uniform quartic reduction. Neither the exact global infimum nor global optimality of the trial field has been established.

## One-third and wall revisions in v10

The [one-third review](research/third-review.md) specifies the shared inputs and analytic obligations. The added [current reconstruction](tools/third_current_review.py) matches the two oriented targets and checks all ten positive blocks by exact leading minors. Both additional one-unit perturbations are rejected. The [full quintic](tools/third_quintic_review.py) passes eight integer positivity tests. The [convolution and walk program](tools/third_series_review.py) checks both endpoint signs and the five budgets. A [rational zero-flux test](tools/third_flat_test.py) proves the upper bound on the one-third bulk ratio.

The [direct energy diagnostic](tools/third_gain_review.py) uses 76-digit decimal arithmetic on twelve fixed-twist rectangles. It is selected by `--numerical`. The uniform asymptotic error, curvature lower bound and the optimization over all links are proved analytically in the [transfer appendix](research/transfer.md).

For the [sharp wall calculation](research/straight-walls.md), the [Sturm program](tools/verify_wall_tension.py) gives the [refined canonical interval](verification/wall-refined.txt). A [separate interval calculation](tools/verify_straight_walls.py) gives a positive lower bound at fixed chemical potential. The rank comparison, canonical limit, transfer identity and semiconcavity estimate are written proofs. The [earlier enclosure](verification/wall-tension-exact.txt) used a coarser grid in energy and a first-order quadrature bound. The angular grid is unchanged.

## Half filling

The [half-filling excerpt](verification/half-replay.txt) contains the six relevant subprocesses of the full run. To select them separately use

~~~sh
python -B -S tools/replay.py --only-half --lean lean --numerical
~~~

The [rational arithmetic program](tools/verify_half.py) checks the polynomial left after clearing denominators, the differentiated primitive, a rational enclosure of $c_0$, eighteen exact matrix examples via realification, layer indexing and the reference cycles. [HalfFlux.lean](lean/HalfFlux.lean) covers thirteen algebraic and arithmetic statements including the kernel comparison and explicit slack over $1/400$. [Walk tests](tools/verify_dirac.py) independently count signed areas through length 32, check the diagonal bridge factor through length eight, and expand formal noncommuting Laurent moments through degree ten. The exact examples test the formulas. The determinant argument itself is dimension-independent and proved analytically.

The [site program](tools/check_half.py) tests 49 fields at 672 cut-frequency combinations, with dimensions two and three, internal ranks one through three and several anisotropies. It assembles the reflected children as full matrices, computes their plaquette defects again and checks the reflection gain against the boundary graph formula. The largest absolute discrepancy in the [recorded run](verification/half-sites.txt) was about $4\times10^{-13}$. Positive-temperature comparisons use 80 terms of the positive lower sum. [Bloch samples](verification/dirac-sites.txt) use two small shifted meshes for the uniform field at six detunings. For $b=\pi/256$, the sampled coefficient is 0.18191 versus the limiting 0.18716. Agreement of two meshes is not an interval enclosure. The [response plot](tools/plot_half.py) uses the recorded samples.

## Evidence by claim

| Claim | Checked computationally | Argument requiring mathematical review |
|---|---|---|
| Theorem 1 | [Lean](lean/LocalCertificate.lean) checks regrouping and selected identities. [Exact rotor test](tools/check_xy.py) covers 64 rational arrays, 2,046 cyclic sign strings and sparse witnesses. | Reflection, comparison with the defect, ideal factorization and matrix-symbol positivity in [the main-text proof](PAPER.md#proof-of-theorem-1). |
| Theorem 2 | [Low-order moments](tools/verify_finite_test.py) in one application. | The spectral mass hypothesis, differentiability and relative approximation in [the proof](research/spectral.md). |
| Theorem 3 | [Primary record](verification/third.txt) checks eight Bernstein runs, coarse returns through order 146 with tail budgets, one 24-dimensional strip block and nine short blocks. [Second record](verification/third-audit.txt) reconstructs the two identities, including 110 short-walk classes. | The pairing, counting reductions, analytic tail majorants, signs and passage to the plane in [the proof](research/third.md). |
| Theorem 4, seven-step input | [Primary record](verification/global-sos.txt) and [second record](verification/global-audit.txt) cover nine blocks and 468 classes. [Residual bounds](verification/ten-step.txt) are separate. | The interpolation reduction, long returns and trace identities in [the proof](research/global-sos.md). |
| Theorems 4, 11 and 12 | [Eight-step matrices, momentum comparison and detuned witness](verification/v12-replay.txt) | [Analytic proof and scope](research/quarter-ratio.md) |
| Theorems 8–9 | [Half-flux checks](verification/half-replay.txt) and [dense examples](verification/half-sites.txt). | [Reflection in a maximal cut, gauge changes, continued fractions, optimization, integer cycles, finite temperature and the plane limit](research/half.md). |
| Theorem 10 | [Walk calculations](tools/verify_dirac.py) and [magnetic bands](tools/check_dirac.py). | [Bridge limit, heat trace estimates, integration, obstruction and one-sided recovery](research/dirac.md). |
| Theorems 5–7 | [Current diagnostics](tools/check_third_current.py), [twist checks](tools/check_twist_locking.py) and selected arithmetic estimates. | Smoothing, complex neighborhoods, quotient convexity, gauge reconstruction, singularity analysis and optimization in [the common proof](research/transfer.md) and [the square proof](research/global-sos.md). |

The first two Gram reconstructions use different path representations and positivity arguments. At one third the secondary reconstruction also checks all oriented strip frequencies and the 25 five-step paths to a displacement of three. The additional one-third programs above give alternative scalar and series calculations. All programs are part of the same research project. The [negative controls](tools/test_rejection.py) change a diagonal by one unit or set it to minus one in memory for each of the four matrix families. All eight corruptions were rejected, bringing the combined count to ten with the additional one-third tests. No data file is modified.

The optional [site diagnostics](verification/third-sites.txt) compare dense finite matrices, spectral pairings, noncommuting mixed moments and the reduced quintic trace. The final column compares with the infinite-plane reference. A small negative entry in a finite cell with free winding effects does not test the plane inequality or the best finite uniform twists. The original current diagnostic uses one representative pair of twists at five sizes in each residue class. Its role is to catch sign and normalization errors.

## Formal scope

The combined run records exact invocations, theorem names, exit codes and every printed axiom report for [HalfFlux](lean/HalfFlux.lean), [LocalCertificate](lean/LocalCertificate.lean), [ThirdFlux](lean/ThirdFlux.lean), [GlobalSOS](lean/GlobalSOS.lean) and [QuarterRatio](lean/QuarterRatio.lean). The cubic checks include contact factorization, the active interpolation remainder, slope cancellation and the final signed budget. These files use only Lean's standard library. Printed dependencies are either empty or standard foundational axioms. There is no formalization of the complete spectral or lattice theorems. Earlier auxiliary Lean files and records are retained where referenced in the quarter appendices.

The optional plotting programs require Matplotlib and NumPy. The GitHub workflow is provided for replay. Remote CI has not been run here. All analytic proofs remain subject to independent review. The archive manifest records byte-level integrity, which is separate from mathematical validity.
