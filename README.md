# Flux rigidity and finite-size ground states of square-lattice fermions

**[Read the paper (PDF)](PAPER.pdf) · [Download the paper (PDF)](https://github.com/wildfew/square-lattice-flux/releases/download/v1.0/PAPER.pdf)**

[Cite on Zenodo](https://doi.org/10.5281/zenodo.24787504)

## Lieb’s quarter-filling question

[Lieb asked](https://web.math.princeton.edu/~aizenman/OpenProblems_MathPhys/9802.OptFlux.html) whether uniform $\pi/2$ flux minimizes the quarter-filled ground-state energy on a periodic square lattice. We prove bulk optimality of the uniform $\pm\pi/2$ fields, with a positive energy cost per unit flux defect for every period. On finite square tori, every minimizer is uniform when $4\mid L$ and $L\ge512$. For all sufficiently large $L=4k+2$, a nonuniform modulation beats the best uniform field by an exponentially small amount. This gives counterexamples to uniform optimality on arbitrarily large finite square tori. [Bulk bound](PAPER.md#theorem-4) · [Finite-size theorem](PAPER.md#theorem-7)

## Further results

- **Flux stability at half and one-third filling.** Positive defect bounds hold for periodic fields of any period. At one-third filling on sufficiently large compatible rectangles of bounded aspect ratio, uniform flux is optimal exactly when both side lengths are divisible by three. [One-third filling](PAPER.md#theorem-6) · [Half filling](PAPER.md#theorem-8)
- **Finite certificates and their limits.** Strict relative bounds for reflection-invariant local energies admit finite sum-of-squares certificates under the stated hypotheses. At half filling the $|b|^{3/2}$ energy cusp excludes a two-sided local Laurent approximation with error proportional to the defect. Determinant reflection still gives a lower bound. [Finite certificates](PAPER.md#theorem-1) · [Gapless obstruction](PAPER.md#theorem-10)

[Supplementary proofs (PDF)](SUPPLEMENT.pdf) · [Manuscript source](PAPER.tex) · [Verification](VERIFICATION.md)

Replay the exact arithmetic checks with Python 3.10 or later.

~~~sh
python -B -S tools/replay.py
~~~
