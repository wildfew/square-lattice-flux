# The flux-phase problem on the square lattice

## Known results and seven open problems

**Companion to the [research manuscript](PAPER.md) · 3 December 2026 · v12**  
[Results at a glance](PAPER.md#results-at-a-glance) · [References](PAPER.md#references) · [BibTeX](references.bib)

Which magnetic flux minimizes the energy of lattice fermions, and what does a defect cost? Lieb's quarter-filled problem [[1]](PAPER.md#ref-1) asks for the minimum on a finite periodic lattice. A bulk comparison asks about energy per site. A local stability test asks whether changing finitely many bonds can lower the energy. Those questions can have different answers for the same field.

This list concerns free spinless fermions on the square lattice with nearest-neighbor hoppings of modulus one. The historical results below are cited by reference number. Theorem numbers refer to the accompanying draft. The seven questions specify what those results leave unresolved. Corrections and pointers to solutions are welcome.

### What is known in this model?

At half filling the qualitative optimality of $\pi$ flux follows from reflection positivity [[2]](PAPER.md#ref-2), [[3]](PAPER.md#ref-3). An extensive defect cost is also known in a discrete gauge model [[4]](PAPER.md#ref-4). For comparison across fillings, the class of fields is critical. The literature treats uniform fields [[5]](PAPER.md#ref-5), perturbations of uniform fields [[6]](PAPER.md#ref-6), an added magnetic energy [[7]](PAPER.md#ref-7) and discrete flux restrictions [[8]](PAPER.md#ref-8). The following bounds in the draft allow arbitrary continuous plaquette phases and every period.

Write $z_f=e^{i\Phi_f}$ for the phase around a plaquette. Brackets average plaquettes or neighboring pairs, with equal weights for both axes. Set
$$
\begin{aligned}
 d_2&=\langle1+\cos\Phi_f\rangle,\\
 d_3&=\tfrac12\langle|1+z_f+\bar z_g|^2\rangle_{f\sim g},\\
 d_4&=\langle\cos^2\Phi_f\rangle+h_4,\qquad
 h_4=\langle1+\cos(\Phi_f+\Phi_g)\rangle_{f\sim g}.
\end{aligned}
$$

Let $\Delta_q$ be the excess grand potential per site relative to the indicated uniform field $U_q$. Use the function $x\mapsto\min(x-\mu_q,0)$ of the hopping operator, with $\mu_2=0$ and the supporting chemical potentials of [Theorems 3 and 4](PAPER.md#theorem-3). The infimum $\gamma_q=\inf_{d_q>0}\Delta_q/d_q$ runs over periodic plaquette fields on the plane with no constraint on mean flux.

| Filling | Uniform reference | Bounds on the bulk ratio | Finite torus at fixed particle number |
|---|---|---|---|
| $1/2$ | $\pi$ | $0.00260347<\gamma_2<0.096$ | [Theorem 8](PAPER.md#theorem-8) fixes the minimizing gauge class on every torus with both sides even and at least four. |
| $1/3$ | $\pm2\pi/3$ | $0.001\le\gamma_3<0.010$ | On sufficiently large compatible rectangles of bounded aspect ratio, uniform flux wins exactly when both sides are multiples of three ([Theorem 6](research/transfer.md)). |
| $1/4$ | $\pm\pi/2$ | $0.0011\le\gamma_4<0.003609122$ | On squares, uniform flux wins for $4\mid L$, $L\ge512$. A modulation wins for sufficiently large $L=4k+2$ ([Theorem 7](research/global-sos.md)). |

The [bounds and trial fields](research/ratios.md) use different defect normalizations at the three fillings. Each lower bound also holds at fixed filling because the reference saturates the grand-potential inequality. An upper test at fixed chemical potential may change the occupied density. The finite comparisons optimize both cycle phases.

<a name="p1"></a>

### 1. Do two alternating fluxes determine the quarter-filled constant?

**Question.** Is $\gamma_4$ equal to the infimum of $\Delta_4/d_4$ over just the fields
$$
 \Phi_{ij}=\pi/2+b+(-1)^{i+j}t,\qquad d_4>0?
$$
Determine the value and whether any periodic field attains it.

**What is already excluded.** With $b=0$ the infimum is the quarter-flux threshold $\chi\approx0.003741444$, also the sharp quadratic quotient over all wave vectors. Taking $b=t^2/8$ beats it for all sufficiently small nonzero $t$. The [finite-amplitude test](research/quarter-ratio.md) gives the stronger upper bound in the table. Chang and Yang [[20]](PAPER.md#ref-20) studied the spectrum of this modulated family.

**A decisive test.** A larger cell must beat a certified lower bound for the *whole* two-parameter family to disprove the reduction. Beating a single sampled field only improves an upper bound. Conversely, a proof of equality must allow sparse defects of finite amplitude. Theorems 11 and 12 leave such sequences possible.

<a name="p2"></a>

### 2. What sets the optimal cost at half and one-third filling?

**Question.** Determine $\gamma_2$ and $\gamma_3$. For each, does restricting both periods to a fixed finite bound leave the infimum unchanged?

**Starting point.** At both fillings zero flux supplies an upper test. At half filling a uniform deviation $b$ from $\pi$ gives $\Delta_2/d_2\sim2c_{\rm D}/\sqrt{|b|}$, so small uniform shifts cannot minimize the quotient. At one third the [three-branch comparison](research/third.md) gives a positive global bound without identifying the least costly perturbation. A first comparison is between the full quadratic quotient at one third and explicit finite-amplitude fields. Problem 1 illustrates why agreement with a single Fourier mode would require a global argument.

<a name="p3"></a>

### 3. Can a one-sided approximation recover the sharp gapless bound?

**Question.** With $\tau$ the averaged diagonal and $H_\pi$ the uniform reference, set
$$
 g_T(x)=-\frac{1}{2\pi}\int_T^\infty\log(1+x^2/t^2)\,dt,\qquad
 \eta(T)=\inf_{d_2>0}\frac{\tau g_T(H)-\tau g_T(H_\pi)}{d_2}.
$$
Does $\lim_{T\downarrow0}\eta(T)=\gamma_2$?

**Why the order of limits matters.** [Determinant reflection](research/half.md) makes the omitted contribution nonnegative. Thus $\eta(T)$ increases as the cutoff falls and lies between $c_0$ and $\gamma_2$ for $0<T\le\sqrt5$. Pointwise convergence at each fixed field leaves a possible loss along sequences with $d_2\to0$. The [$3/2$ obstruction](research/dirac.md) rules out a fixed finite Laurent density with two-sided error $O(d_2)$ for the full energy. A positive answer would give one-sided finite proofs of every strict submargin by first fixing $T>0$.

<a name="p4"></a>

### 4. Which nonperiodic fields resist every finite change?

**Question.** At $q=3,4$, can a field with zero defect density and two opposite orientations at infinity be stable against every finitely supported bond variation?

**One precise test.** Let $H_{\Lambda_L}(A)$ be the restriction to centered open squares and $F_L(A)=\operatorname{Tr} f_{\mu_q}(H_{\Lambda_L}(A))$. Call $A$ locally stable if
$$
 \liminf_{L\to\infty}\big[F_L(A+B)-F_L(A)\big]\ge0
$$
for every antisymmetric angle increment $B$ supported on finitely many bonds. Begin with a straight interface, allowing its profile to vary in a finite strip. Periodization controls the energy per site up to a perimeter error in total energy. That error is large enough to hide the cost of the interface itself. A density equality alone therefore cannot settle this test.

<a name="p5"></a>

### 5. Does a straight quarter-filled wall lower its energy by relaxing?

**Question.** Start with the [two-wall stripe](research/straight-walls.md) on an even square torus. Hold the two bulk orientations fixed outside strips of width $w$ around the walls. At fixed particle number $L^2/4$, minimize over admissible phases in the strips and both twists. Denote the minimum by $E_w(L)$, taking the two domains to have equal widths before relaxation. Is
$$
 \inf_{w\ge1}\liminf_{\substack{L\to\infty\\L\ {\rm even}}}
 \frac{E_w(L)-E_U(L)}{2L}
 \ <\ \sigma_{\rm wall}\,?
$$

**Benchmark.** The prescribed jump gives $0.04843735<\sigma_{\rm wall}<0.04843767$ per unit length. The denominator counts two interfaces. A strict improvement for one fixed strip width would answer the question. This canonical line energy and the all-period grand-potential ratio in Problem 1 use different constraints.

<a name="p6"></a>

### 6. At which rational fillings is matched flux optimal in the bulk?

**Question.** For coprime $0<p<q$ with $p/q\le1/2$, does a uniform field of flux $2\pi p/q$ minimize the energy density at fixed filling $p/q$ among all periodic plaquette fields? At which fillings is there a positive cost per unit defect?

**First case beyond the table.** At $1/5$, take $S=\{e^{2\pi i/5},e^{-2\pi i/5}\}$ and the defect $D$ of [Theorem 1](research/local.md). Seek a supporting chemical potential and a lower bound $c\langle D\rangle$ with $c>0$, or a field with strictly lower canonical energy density. Failure of a proposed positive constant alone would leave qualitative optimality open.

The [finite-torus instability](research/all-denominators.md) for $1/q$, $q\ge3$, permits a gain that vanishes per site. The Harper polynomial [[14]](PAPER.md#ref-14), [[16]](PAPER.md#ref-16) acquires more inverse branches as $q$ grows. An extension must control their interpolation errors and the cancellation of the uniform first variation.

<a name="p7"></a>

### 7. How large must a finite certificate be?

**Question.** Under the hypotheses of [Theorem 1](research/local.md), fix a local model and a margin $\varepsilon=\gamma-b>0$. How do the required support radius and Laurent degree of the squares grow as $\varepsilon\downarrow0$? Which additional hypotheses permit a certificate at $b=\gamma$?

**Starting point.** Reflection gives a boundary error proportional to the defect times the inverse block size. The subsequent positive-matrix factorization can be much larger. A bound on block size alone need not control the final Gram dimension. The [spectral extension](research/spectral.md) adds a smoothing and truncation step. A useful first target is an explicit degree estimate for a fixed number of wells and fixed interaction range, with the coefficient and conditioning parameters stated. The [rotor example](research/local.md) shows that a sharp finite certificate can coexist with arbitrarily dilute equality patterns.
