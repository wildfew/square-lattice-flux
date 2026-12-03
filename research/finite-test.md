# Finite polynomial tests for a positive all-period grand potential bound

Write $d=G+h$ and $\Delta=\omega_{\mu_0}(A)-\omega_{\mu_0}(\pi/2)$ as in the [bulk reduction](grand-reduction.md). Throughout, periodicity refers to **plaquette angles on the plane**. A periodic bond gauge is unnecessary. Define
$$
 \gamma_4=\inf_{d>0}\Delta/d
$$
over all such patterns, with no limit on the period. The same infimum results if only periodic bond gauges are used. Indeed, approximate the mean flux by a rational multiple of $2\pi$ by shifting the angles slightly. Continuous spectral functions have continuous diagonal means by uniform polynomial approximation. A rational mean admits a periodic bond realization on a multiple of the cell by the product constraint.

**Proposition.** The number $\gamma_4$ has arbitrarily accurate finite upper and lower bounds given by optimization of rational polynomials on products of circles. In particular $\gamma_4>0$ is equivalent to the success of some finite test below. A positive certificate would imply the full finite-volume result B. A strictly negative upper bound would imply an extensive violation. The [seven-step Gram decomposition](global-sos.md) separately proves the positive sign. The error estimates are large and no computational feasibility claim is made.

## A certified upper bound from a vanishing checkerboard

[Theorem 11](quarter-ratio.md) identifies the following limit as the sharp quadratic threshold. It also gives a strictly smaller all-period upper bound by shifting the mean flux.

For a horizontal checkerboard bond phase of amplitude $\theta$ relative to $U$, the plaquette deviations are $\pm2\theta$. Thus $h=0$ and $d=G=z^2$ for $z=\sin(2\theta)$. Write $x=\sin a$, $y=\sin b$, $t=2\cos(2a)+2\cos(2b)$ and $s(t)=\sqrt{4+\sqrt{12+t}}$. By the [two-periodic spectrum](global-cell.md) the occupied energy per site is $-\langle s(t-8zxy)\rangle/4$ for sufficiently small $z$, with independent uniform angles $a,b$. Occupation stays at one quarter. The linear term integrates to zero, and
$$
 \gamma_4\le\lim_{z\to0}\Delta/z^2=-8\langle x^2 y^2 s''(t)\rangle
 \ \in\ (0.0037414437,0.0037414440).
$$
For $m_k=\binom{k}{k/2}$ at even $k$ and zero otherwise, the average of $x^2(2\cos(2a))^k$ is $m_k/2-m_{k+1}/4$. The [integer checker](../tools/verify_finite_test.py) applies the binomial theorem to the Taylor series through order 40. On $|t|=11$, $|s|<3$. Since $|t|\le4$ on the integration domain, the omitted terms are bounded in total by $3\cdot41\cdot40(4/11)^{41}$ using a geometric ratio below one half. The result also serves as a check that the minimum of the [sampled ratios](../verification/grand-ratio.txt) overstates the infimum.

## 1. Removing the spectral kink with relative error

For rational $0<\epsilon\le 1/100$, convolve $f(x)=\min(x-\mu_0,0)$ with a probability kernel proportional to $(1-t^2/\epsilon^2)^{20}$ on $[-\epsilon,\epsilon]$ and zero outside. Denote the result by $F$. It agrees with $f$ on the uniform spectrum and on nearby uniform spectra. Elsewhere $0\le f-F\le\epsilon$, supported within $\epsilon$ of the kink. The spectral count in [the twist proof](grand-reduction.md) and the [eight-step residual bound](continuous-walls.md) give
$$
 0\le\Delta-[\tau F(H)-\tau F(H_U)]
 \le 352\epsilon d/36<10\epsilon d
 \qquad(d>0).
 \tag{1}
$$
For the plane one may first average over compatible torus twists and then pass to irrational mean flux by continuity of both spectral functions. The inequality with a non-strict upper constant holds at $d=0$ too.

## 2. Local polynomials with their linear responses removed

Put $T_n(\cos t)=\cos(nt)$ and let $p_{n,z}$ be the average over the four corners of face $z$ of the diagonal of $T_n(H/4)$. Its spatial average is the trace per site. It is a real trigonometric polynomial with rational coefficients in the face sines and cosines, determined by the faces at maximum distance at most $s=n+1$ from $z$. This follows by expanding closed walks. Write $U$ for the constant angle $\pi/2$ and define
$$
 Q_{n,z}=p_{n,z}-p_{n,z}(U)+
 \sum_w(\partial_{\Phi_w}p_{n,z})(U)\cos\Phi_w,\qquad Q_n=\langle Q_{n,z}\rangle_z .
$$
Conjugation gives $p(-\Phi)=p(\Phi)$. Hence the constant and every first partial derivative of $Q_{n,z}$ vanish at **both** uniform orientations. The derivatives at $U$ are rational. In the spatial mean the correction is just $C$ times the constant-field angular derivative of $p_{n,0}$ at $U$.

For $n\ge1$ set $B_n=1000s^{10}(2s+1)^4$. We will use
$$
 \mathbb E|Q_{n,z}|\le B_n d. \tag{2}
$$
The expectation is over uniform translations of the original pattern. It also holds for a fixed site of a reflected sample of the pattern, described below. In either case a face is uniformly distributed, and each fixed nearest-neighbor step maps to a translated coordinate step, its reverse, or a repeated face. Choose the nearest sign of $i$ at the central face. Its chord error has root mean square at most $\sqrt{2G}$. A step between different sampled sites costs at most $|1+e^{i(\Phi_p+\Phi_q)}|$ by composing with the isometry $w\mapsto-\bar w$ fixing both signs. The root mean square cost is at most $2\sqrt h$ for either axis. A repeated face needs no step. Each face in the square can therefore be compared to this same sign in at most $2s$ steps. Its principal angular deviation $u_w$ satisfies
$$
 \mathbb E u_w^2 \le(\pi/2)^2(\sqrt{2G}+4s\sqrt h)^2\le90s^2 d.
$$
To bound second derivatives, freeze all but one or two angles. Each frequency has absolute value at most $s^2$ by the winding count, each Fourier coefficient has modulus at most one by the contraction bound on $T_n$, and there are at most $(2s^2+1)^2$ coefficients. Each second derivative of $p$ is bounded by $9s^8$, and the correction adds at most that much. Taylor's formula on the segment from the chosen orientation gives $|Q_{n,z}|\le9s^8(\sum_w |u_w|)^2$. Cauchy–Schwarz on the at most $(2s+1)^2$ faces proves (2).

For example, the first nonzero spatial corrections are $Q_6=3h/16$ and $Q_8=(\tau R^2-384h)/512$. Expanding the Chebyshev recurrence and identifying translated winding monomials verifies both formulas, with $Q_2=Q_4=0$. [Exact small-order calculation](../tools/verify_finite_test.py)

Expand $F(4\cos\theta)=\sum_{n\ge0}a_n\cos(n\theta)$. The constant-field derivative of its trace vanishes at $U$ by the choice of $\mu_0$ and the uniform gap. Thus the summed corrections vanish and
$$
 \tau F(H)-\tau F(H_U)=\sum_{n\ge1}a_n Q_n .
$$
Termwise differentiation follows from the same frequency bounds and $|a_n|\le A_\epsilon/n^{18}$ by integration by parts. A computable $A_\epsilon$ is twice an upper bound on the eighteenth derivative in $\theta$. Such a bound follows by differentiating the piecewise polynomial convolution on its three intervals, using $|\sin\theta|,|\cos\theta|\le1$ and $|\mu_0|\le2$. The kernel has nineteen continuous derivatives. The slope $\mu_0$ is computable to arbitrary precision by the [gap derivative identity](finite-radius.md) and the [convergent coefficient series](coarse-trace.md). Hence rational approximations $b_n$ to all finitely many $a_n$ can be enclosed by quadrature with a derivative bound.

Choose $N$ and rational $b_1,\ldots,b_N$. The finite polynomial $P=\sum_{n=1}^N b_n Q_n$ satisfies
$$
 |\Delta-P|\le e\,d,\qquad
 e=10\epsilon+\sum_{n\le N}|a_n-b_n|B_n+
 A_\epsilon\sum_{n>N}B_n/n^{18}.
 \tag{3}
$$
One may replace $e$ by any rational upper bound. For example $B_n\le1000\cdot2^{10}5^4 n^{14}$ gives an integral tail bound using $1/(3N^3)$. Taking $\epsilon$ small first, then $N$ large and finally the coefficient intervals narrow makes $e$ arbitrarily small. Approximating uncorrected coefficients directly would leave a linear error at an arbitrarily small defect density.

## 3. A finite test by reflection of face values

Take an $M\times M$ array of arbitrary circle values, $M>2(N+1)$. Extend it by listing the indices $0,1,\ldots,M-1,M-1,\ldots,1,0$ periodically along each axis. Use the flux values themselves under this reflection. Evaluate $P_B,d_B$ on the resulting $2M$-periodic plane pattern $B$. This requires only finitely many closed walks. For a proposed rational $b$, test
$$
 P_B\ge b\,d_B\qquad\text{for every array of the }M^2\text{ circle values}. \tag{4}
$$
This is a finite polynomial inequality with rational coefficients subject to $x_j^2+y_j^2=1$. It is decidable by real quantifier elimination. No division by a vanishing denominator is required.

To transfer a successful test, take the original array from a uniformly translated patch of an arbitrary periodic input and average also over the reflected cell. Exactly a fraction $1/M$ of steps on each axis repeat the same face. A repeated face has pair penalty $1+\cos(2\Phi)=2\cos^2\Phi$. Thus
$$
 \mathbb E d_B=(1+2/M)G+(1-1/M)h .
$$
For each order $n$, the fraction of centers within $s$ positions of a fold in either direction is at most $4s/M$. Away from a fold the expected value is $Q_n$ by translation and reflection symmetry. A spatial reflection reverses magnetic orientation, and complex conjugation restores it without changing the real diagonal. Averaging over the four corners makes the choice of face center equivariant. At a fold both expected absolute values are bounded by (2). Consequently
$$
 |\mathbb E P_B-P|\le Kd/M,\qquad
 K=8\sum_{n\le N}|b_n|(n+1)B_n.
$$
A successful test proves $\gamma_4\ge b-e-(K+2|b|)/M$. A failed test gives a reflected pattern with $d_B>0$ and $\gamma_4<b+e$. In particular a failure with $b+e<0$ is a strict counterexample test.

For clarity, let $\beta$ be the supremum of the successful $b$ for fixed data. Since $|P_B|\le Dd_B$ with $D=\sum_{n\le N}|b_n|B_n$, it lies in $[-D,D]$. The two bounds give
$$
 \beta-e-(K+2D)/M\ \le\ \gamma_4\ \le\ \beta+e .
$$
First choose data making $e$ small, then $M$ large, and bisect (4) in $[-D,D]$. This proves the proposition. In particular the reflected samples need no constraint on their mean flux. Imposing a periodic link gauge on the original $M\times M$ array could invalidate the averaging argument.

The quantitative losses here grow quickly with spectral degree. This reduction supplies a convergent finite hierarchy. The positive sign follows separately from the [Gram identity](global-sos.md). [Exact checks of low orders and reflection averages](../verification/finite-test.txt)
