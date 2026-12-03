# Research log

[Manuscript](PAPER.md) · [Open problems](OPEN_PROBLEMS.md) · [Verification scope](VERIFICATION.md) · [Offline panel](index.html)

## v12 · 3 December 2026 · Exposition and references

The English manuscript now names the flux-rigidity bound (Theorem 4), the $3/2$ obstruction (Theorem 10) and the quarter-flux threshold for quadratic response (Theorem 11). The [five-row table](PAPER.md#results-at-a-glance) states the normalizations. [Seven questions](OPEN_PROBLEMS.md) distinguish bulk ratios, fixed-density energies and finite perturbations. This revision changes the presentation and bibliography. All twelve theorem numbers, hypotheses and conclusions are retained.

The [reference list](PAPER.md#references) follows the [Physical Review reference guidance](https://journals.aps.org/authors/references-physical-review-physical-review-letters) on order of first citation and the [editors' guidance on article titles](https://journals.aps.org/edannounce/article-titles-in-the-reference-list). The [BibTeX entries](references.bib) use the same order. The preprint bibliographies of [Lieb](https://arxiv.org/pdf/cond-mat/9410025#page=8), [Macris and Nachtergaele](https://arxiv.org/pdf/cond-mat/9604043#page=23) and [Goller and Porta](https://arxiv.org/pdf/2501.10065#page=61) end at 20, 15 and 21, respectively. These three examples served as a size comparison. Each entry in the paper is tied to a specific point in the text.

The sources were checked on 3 December 2026. The quarter-filled question is from [Lieb's problem statement](PAPER.md#ref-1). The discrete comparison uses the [journal version](PAPER.md#ref-4). The uniform-field calculation credits all four authors in the [publisher record](PAPER.md#ref-5). The obstruction involving unique ground-state measures is sourced to [Miękisz’s 1998 paper](PAPER.md#ref-10). The cusp exponent is credited to [Tan and Thouless](PAPER.md#ref-6) and the modulated field family to [Chang and Yang](PAPER.md#ref-20). The references document the distinctions in the manuscript. They do not establish that a question has never appeared elsewhere. External works are linked under their own publication terms.

The [v12 replay](verification/v12-replay.txt) covers the original computational arguments. The dated draft and package are local. External review of the analytic proofs remains necessary.

## v11 · 3 December 2026 · Quarter-filled optimal ratio

[Proof](research/quarter-ratio.md) · [Recorded checks](verification/v11-replay.txt)

1. The pure checkerboard first looked like a candidate for the unrestricted optimum. Its exact infimum coincides with the minimum quadratic quotient over all wave vectors, uniquely at $(\pi,\pi)$. Changes in occupied spectral weight at large amplitudes preserve the lower bound in this family.
2. Decreasing the mean flux gave no improvement. The sign of the mixed third derivative suggested increasing it. The shift $b=t^2/8$ gives a strict improvement over $\chi$. A different finite-amplitude field with rational complex phases and a polynomial valid on the whole spectrum gives $\gamma_4<0.003609122$.
3. Raising the target while keeping the old seven-step multiplier failed. Adding mixed moments, retaining the exact $v^2$ term and going to eight steps produced a certificate of $\gamma_4\ge0.0011$. Two reconstructions check fourteen blocks and 2,629 coefficient classes. The second required a larger integer scale to control rounding in triangular elimination.
4. Two necessary conditions on minimizing sequences follow from relative approximation. Neither excludes dilute defects of finite amplitude. A global reduction to the two-parameter family is unresolved.
5. Theorem 12 first controls changes of orientation, then compares the quadratic response at all momenta and reduces the cubic and quartic averages. Completing the square gives the sharp first correction under a small angular cap.
6. [Chang and Yang](https://arxiv.org/abs/cond-mat/0308338) studied the spectrum and symmetries of the same modulated fields. Our comparison concerns the defect quotient.

## v10 · 3 December 2026 · Independent reconstructions and wall energy

[Recorded checks](verification/v10-replay.txt)

1. The [bulk ratios](research/ratios.md) use $\gamma_q$ at fixed chemical potential. The canonical cost per unit length of a prescribed sharp wall is $\sigma_{\rm wall}$. Semiconcavity gives second-order angular quadrature error and the [interval](verification/wall-refined.txt) $(0.04843735,0.04843767)$.
2. The [one-third audit](research/third-review.md) adds a third Gram reconstruction, a second quintic comparison and a separate order-146 walk budget. Two additional in-memory corruptions were rejected.
3. The [rectangle proof](research/transfer.md) gives a curvature bound of $9/4000$ and relative remainder $O(1/k)$. Twelve fixed-twist energy differences were also checked at 76 decimal digits.
4. Section 7 distinguishes periodic plane fields, growing-box density statements and finite-torus classifications. Theorem 8 needs no aspect-ratio bound or asymptotic size threshold.

## v9 · 3 December 2026 · Gapless half filling

[Reflection argument](research/half.md) · [Heat trace](research/dirac.md) · [Half-filling replay](verification/half-replay.txt) · [Full replay](verification/v9-replay.txt)

1. The reference has positive spectral mass in every neighborhood of zero. A finite twist can move the discrete mesh away from a contact, but cannot repair the bulk hypothesis.
2. Reflection at each imaginary frequency gives an explicit boundary resolvent mismatch. A cut alone controls too few plaquettes. Choosing a maximal parallel pair and optimizing a determinant functional with a total defect term removes the volume loss. This argument works for finite-rank unitary links and direction-dependent amplitudes.
3. Integrating the high-frequency estimate gives $c_0=(9\pi-28)/(15\sqrt5\,\pi)>1/400$. The first off-diagonal term of the high-frequency expansion fixes each cycle product.
4. Closed-walk areas and two-step turns give the $3/2$ cusp. This excludes two-sided relative approximation of the full energy. The retained high frequencies still have a one-sided finite proof.

The literature check included [Lieb's matrix extension](https://arxiv.org/pdf/cond-mat/9410025), [Macris and Nachtergaele, Theorem 1.4](https://arxiv.org/pdf/cond-mat/9604043), [Goller and Porta, Proposition 3.11](https://arxiv.org/pdf/2501.10065), [Tan and Thouless](PAPER.md#ref-6), [Bellissard and collaborators](PAPER.md#ref-19) and [Lieb and Loss](PAPER.md#ref-18). The key distinctions are continuous phases, a frequency-resolved modulus and the scope of the local approximation.

## v8 · 3 December 2026 · Finite proofs and the one-third application

[Local theorem](research/local.md) · [Spectral extension](research/spectral.md) · [One-third proof](research/third.md) · [Recorded checks](verification/replay.txt)

1. The first gap at one third has width $3-\sqrt3$. The analogous half-filled gap test failed and led to the separate argument in v9.
2. A fixed absolute error can mask a dilute wall. Cancelling local first derivatives before reflecting a block leaves an error bounded pointwise by a fixed defect times $O(1/M)$. Requiring each reference value to be rational complex would exclude the cube roots of unity. Interpolation modulo $P$ only requires its coefficients to belong to that field.
3. One third needs contact interpolation at three branches. Retaining signed mixed moments and a strip inequality controls correlations between the closing phase and short amplitudes. Cyclically reduced returns were enumerated through length 14, with coefficient recurrence to order 146 and rational tail estimates. Floating-point search supplied candidates.
4. The second reconstruction initially used too little integer precision and reversed a noncommuting mixed term. Increasing the scale, checking the diagonal remainder and returning to the ordered matrix-element formula resolved both errors without changing the supplied matrices. Dense matrices were used as diagnostics.
5. A finite torus may lack bipartite symmetry. The common finite-volume proof smooths the plane trace first, uses short paths to localize competitors and then improves the error exponentially. Both nonzero residues at one third were checked for their projected currents and curvatures.
6. The v8 replay included three Lean files and six in-memory negative controls. All six altered inputs were rejected.

The method was compared with the local-energy and positivity literature in [references 9–13](PAPER.md#ref-9). Earlier scans covered journal sites, arXiv, public code metadata and the mathematical physics problem archive. The general rational-density material in the appendices concerns finite volume.

## What would invalidate an argument?

A periodic plane field below the relevant local inequality, or a violation of a long-return bound, would require revisiting the analytic proof. A single finite twist with a favorable winding term tests a different statement. An incorrect Gram denominator, failed positivity test, coefficient mismatch, Bernstein box or tail estimate would invalidate the corresponding computational step. The finite conclusions also depend on uniform gap control, strict convexity after gauge reduction and the constants at the branch points. These require mathematical review in addition to the replay.
