# The uniform Dirac cusp and the obstruction to local relative approximation

[Main manuscript](../PAPER.md) · [Gapless lower bound](half.md)

## 1. What fails at half filling

Work on the infinite square lattice with unit-modulus hopping, uniform flux $\pi+b$ for real $b$ in radians, and one spinless species. Let $H_b$ denote the hopping operator and $e(b)=-\tau|H_b|/2$ its half-filled energy density.

**Theorem 10 (the $3/2$ obstruction).** As $b\to0$,
$$
 e(b)-e(0)=\frac{\zeta(3/2)}{\sqrt2\,\pi^2}|b|^{3/2}+o(|b|^{3/2}). \tag{1}
$$
It follows that no fixed finite-range Laurent polynomial $F$ of the face variables, and no finite constant $C$, can satisfy
$$
 \big|\Delta_2-\langle F\rangle\big|
 \le C\langle 1+\cos\Phi\rangle \tag{2}
$$
on all periodic face fields. Even restriction to constant fields disproves (2).

Tan and Thouless obtained the $3/2$ law by discrete Dirac analysis. Here we derive the coefficient from the lattice heat trace, using the closed-walk area law and an estimate on the two-step turns. [Tan and Thouless](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.46.2985) · [Bellissard et al.](https://arxiv.org/abs/alg-geom/9708015)

## 2. Closed square walks

Let $A_n$ be the signed area, with winding multiplicity, of a uniformly chosen $n$-step square walk conditioned to return, $n$ even and positive. We use
$$
 \mathbb E A_n^2\le Cn^2,\qquad
 \mathbb E e^{ix A_n/n}\longrightarrow \frac{x/4}{\sinh(x/4)}. \tag{3}
$$
The value at zero is one. The convergence is uniform on compact $x$ intervals by the second moment bound. Here and below $C$ may change between estimates.

For a proof, use diagonal increments $\xi=\Delta x+\Delta y$ and $\eta=\Delta x-\Delta y$. Each is a sequence of independent symmetric signs before conditioning. The two sequences remain independent upon imposing zero sum separately on each. The polygon area formula gives, up to orientation,
$$
 A_n=\tfrac14\sum_{i,j=1}^n \xi_i\,\operatorname{sign}(j-i)\,\eta_j .
$$
Each conditioned covariance is $n/(n-1)$ times the orthogonal projection off constants. Thus for any real matrix $B$, $\mathbb E|\xi^TB\eta|^2\le4\|B\|_F^2$, proving the first assertion. Divide the indices into $m$ consecutive blocks of nearly equal size. In the kernel replace all within-block entries by zero. The change in $A_n/n$ has squared mean at most $C(1/m+1/n)$ since only within-block pairs change.

For fixed $m$, the block sums of either bridge divided by $\sqrt n$ converge to a centered Gaussian vector with covariance $m^{-1}I-m^{-2}{\bf1}{\bf1}^T$. To verify this directly, for block sizes $n_i$ the probability of sums $h_i$ with total zero is
$$
 \frac{\prod_i\binom{n_i}{(n_i+h_i)/2}}{\binom n{n/2}} .
$$
Stirling's formula on $|h_i|\le K\sqrt n$ gives relative weights $\exp(-\sum_i h_i^2/(2n_i))(1+o(1))$ uniformly on the admissible parity grid, up to a constant independent of $h$. The covariance bound gives tightness outside such boxes as $K\to\infty$. Riemann sums on the first $m-1$ coordinates yield the stated Gaussian law, equivalently independent block Gaussians conditioned on zero sum.

For clarity, let $P$ remove the constant functions in $L^2[0,1]$ and let $K$ have kernel $\operatorname{sign}(t-s)$, acting in $t$ with output coordinate $s$. Realize the block Gaussians as independent Gaussian linear functionals applied to the projected block indicators. More explicitly, for a real orthonormal basis use two independent lists of independent standard normal variables $(g_i)$ and $(h_j)$. An operator $T$ with square-summable matrix defines the bilinear random variable $\sum_{ij}T_{ij}g_i h_j$ in $L^2$, with squared norm $\sum_{ij}|T_{ij}|^2$. The limiting block variable uses $P K_m P/4$, where $K_m$ vanishes on equal blocks and agrees with $K$ elsewhere. These operators converge in Hilbert–Schmidt norm to $PKP/4$. This and the preceding discrete error estimate justify first taking $n\to\infty$ and then $m\to\infty$.

On $e^{2\pi i k s}$ for $k\ne0$ the operator $PKP$ has eigenvalue $-1/(\pi i k)$ by integration. In a real sine-cosine pair the two singular values are both $1/(\pi k)$ for $k>0$. The characteristic function of a product of independent standard normals is $(1+x^2)^{-1/2}$ by conditioning on one variable. Applying the real singular value decomposition on each pair gives
$$
 \prod_{k\ge1}\left(1+\frac{x^2}{16\pi^2k^2}\right)^{-1}
 =\frac{x/4}{\sinh(x/4)},
$$
using the product for the hyperbolic sine. This proves (3).

## 3. The heat trace of the straight two-step transports

Take unitary shifts $U,V$ with $UV=-e^{ib}VU$. The canonical trace kills every monomial of nonzero net displacement and has $\tau I=1$. It is the diagonal per site in the magnetic representation, including at rational flux. Set
$$
 X=U+U^*,\quad Y=V+V^*,\quad
 A=X^2+Y^2=4I+U^2+U^{-2}+V^2+V^{-2},\quad
 H_b^2=A+bM ,
$$
where $M=(XY+YX)/b$ at $b\ne0$. The commutation relation of $U^2,V^2$ has phase $4b$. Write $F_b(s)=\tau e^{-sA}$ and $K_b(s)=\tau e^{-sH_b^2}$. At $b=0$ we have $F_0=K_0$. We may take $b>0$ by conjugation.

If $p_n$ is the return probability of the simple square walk, then $p_n=0$ for odd $n$ and $p_n=4^{-n}\binom{n}{n/2}^2$ for even $n$. Expansion of the four shifts gives
$$
 F_b(s)=e^{-4s}\sum_{n\ {\rm even}}\frac{(4s)^n}{n!}\,p_n\,\mathbb E\cos(4b A_n),
$$
with the zeroth term equal to one inside the sum. The minus signs in the exponential cancel on even returns. Since $p_n\le C/(1+n)$, (3) and $1-\cos w\le w^2/2$ yield
$$
 0\le F_b(s)\le F_0(s)\le C/(1+s),\qquad
 0\le F_0(s)-F_b(s)\le Cb^2s . \tag{4}
$$
Indeed the sums are expectations for a Poisson variable of mean $4s$. For the second bound use $n^2p_n\le Cn$.

For fixed $u>0$ put $s=u/b$. The Poisson variable divided by $4s$ tends to one, and the probability of even parity tends to $1/2$. On even indices $p_n\sim 2/(\pi n)$ by Stirling. The region outside $[2s,6s]$ is exponentially small by the exponential moment of a Poisson variable. Inside it $p_n/b$ is bounded in terms of $u$. In (3) the argument $4bn$ tends in probability to $16u$. It follows that
$$
 \frac{F_b(u/b)}b\longrightarrow \frac{1}{4\pi u}\frac{4u}{\sinh(4u)}
 =\frac1{\pi\sinh(4u)},\qquad
 \frac{F_0(u/b)}b\longrightarrow\frac1{4\pi u}. \tag{5}
$$

## 4. Restoring the two-step turns

The cross term $bM$ cannot be dropped at times of order $1/b$. We show
$$
 \frac{K_b(u/b)}b\longrightarrow \frac1\pi\coth(4u). \tag{6}
$$
The following estimates are uniform for $0<b\le1$,
$$
 \|M\|\le4,\qquad
 0\le16I-M^2\le C(A+bI),\qquad
 \|[A,M]\psi\|\le Cb\big(\|A^{1/2}\psi\|+b\|\psi\|\big). \tag{7}
$$
Here is a verification retaining the order of the factors. In the basis $U^\sigma V^\rho$, $\sigma,\rho=\pm1$, the coefficients of $M$ are $(1-e^{-i\sigma\rho b})/b$. Their moduli are at most one and $M=i(U-U^*)(V-V^*)+O(b)$ in operator norm. Put $D=V-V^*$ and $T=i(U-U^*)D$. Then
$$
 16I-T^*T=4Y^2+D^*X^2D .
$$
The anticommutator $XD+DX$ has norm at most $4b$ by the same phase calculation. Thus $\|XD\psi\|\le2\|X\psi\|+4b\|\psi\|$, proving the middle estimate in (7) since $M=M^*$ and $\|M-T\|=O(b)$. For the last estimate, commuting $U^2+U^{-2}$ past $U^\sigma V^\rho$ gives on the right a combination of $U^2-U^{-2}$ with coefficient $O(b)$ and $U^2+U^{-2}$ with coefficient $O(b^2)$. Now $U^2-U^{-2}=(U-U^*)X$. The $V$ calculation gives the corresponding bound with $Y$. This proves (7).

By integrating the commutator of the heat operator and using $\|A^{1/2}e^{-vA}\|\le C v^{-1/2}$,
$$
 \|[e^{-sA},M]\|\le Cb(\sqrt{s}+bs). \tag{8}
$$
Expand $K_b(s)$ in the time-ordered exponential series. The term of order $l$ is $(-bs)^l$ times the integral of
$$
 \tau(e^{-s\theta_0 A}M e^{-s\theta_1 A}\cdots M e^{-s\theta_l A})
$$
over the simplex $\theta_i\ge0$, $\sum\theta_i=1$ of coordinate volume $1/l!$. For each point keep a longest heat factor aside by cyclicity. The remaining factors have total norm at most $4^l$. Positivity of the reserved factor and (4) bound the absolute integrand by
$$
 4^l F_b(s/(l+1))\le C 4^l(l+1)/(1+s). \tag{9}
$$
Every odd term vanishes under $U\mapsto-U$, which preserves the trace and $A$ and reverses $M$.

For fixed $u>0$ and $s=u/b$, move the remaining heat factors across $M$ while leaving the reserved one untouched. Each commutator is $O_u(\sqrt b)$ in operator norm by (8), and the reserved trace is $O_{u,l}(b)$. For fixed $l$ the integrand is therefore $\tau(e^{-sA} M^l)+o_{u,l}(b)$ uniformly in the simplex. For even $l$, functional calculus and (7) bound $0\le4^l I-M^l\le C_l(A+bI)$. The resulting trace error is $O_{u,l}(b^2)$, since $\tau(A e^{-sA})\le C s^{-1}F_b(s/2)$ and $b F_b(s)=O_u(b^2)$. Dividing by $b$, (9) supplies the summable majorant $C_u(4u)^l(l+1)/l!$. Thus the limiting sum multiplies (5) by $\sum_{l\ {\rm even}}(4u)^l/l!=\cosh(4u)$, proving (6).

## 5. The energy integral

For $0<u=bs\le1$, the vanishing odd terms and (9) give
$$
 |K_b(s)-F_b(s)|\le C(bs)^2/(1+s)\le Cb^2s.
$$
Together with (4) this is at most $Cbu$ for $|K_b(u/b)-F_0(u/b)|$ after increasing $C$. For $u\ge1$, monotonicity of the heat traces and the bound at $u=1$ give $|K_b(u/b)-F_0(u/b)|\le C b$. Hence
$$
 b^{-1}|K_b(u/b)-F_0(u/b)|\le C\min(u,1). \tag{10}
$$
This estimate makes the scaling limit integrable at both endpoints. The scalar formula $\sqrt{x}=(2\sqrt\pi)^{-1}\int_0^\infty (1-e^{-sx})s^{-3/2}ds$ and (5)–(6) give
$$
 \begin{aligned}
 \lim_{b\downarrow0}\frac{e(b)-e(0)}{b^{3/2}}
 &=\frac1{4\pi^{3/2}}\int_0^\infty
     \left(\coth(4u)-\frac1{4u}\right)u^{-3/2}\,du\\
 &=\frac{\zeta(3/2)}{\sqrt2\,\pi^2}.
 \end{aligned}
$$
Indeed set $v=4u$, expand $\coth v-1/v=2v\sum_{k\ge1}(v^2+\pi^2 k^2)^{-1}$ and use $\int_0^\infty v^{-1/2}(v^2+a^2)^{-1}dv=\pi/(\sqrt2 a^{3/2})$. All summands are nonnegative. This proves (1).

On a uniform field any fixed local Laurent density restricts to an analytic function of $b$. If (2) held, its value and first derivative would both have to vanish at $b=0$, since $1+\cos(\pi+b)=1-\cos b=O(b^2)$. Its remaining contribution is $O(b^2)$, contradicting (1). In particular the ratio $\Delta_2/d_2$ diverges along these homogeneous perturbations. The contradiction holds for every finite $C$, even if it depends on the approximating polynomial.

## 6. A one-sided replacement

For a cutoff $T>0$ define the smooth function
$$
 g_T(x)=-\frac1{2\pi}\int_T^\infty\log(1+x^2/t^2)\,dt .
$$
By [Theorem 9](half.md), applied on growing even boxes and then passed to the plane at each positive frequency,
$$
 \Delta_2\ \ge\ \tau g_T(H)-\tau g_T(H_\pi)
 \ \ge\ c_0 d_2\qquad (0<T\le\sqrt5).
$$
The integrals pass through the spectral means by the integrable bound $\log(1+16/t^2)$. For the full interval starting at zero the energy formula uses bipartite symmetry. Only the upper tail needs to be represented locally.

**Corollary.** For every $c<c_0$ there exist $\epsilon>0$, a finite-range Laurent polynomial $F$ and finitely many local $v_j$ with
$$
 \big|\tau g_{\sqrt5}(H)-\tau g_{\sqrt5}(H_\pi)-\langle F\rangle\big|
 \le \epsilon d_2,\qquad
 \langle F\rangle-(c+\epsilon)d_2=\sum_j\langle |v_j|^2\rangle .
$$
Indeed $g_{\sqrt5}$ is analytic near the real spectral interval. The local Chebyshev representatives in [the spectral proof](spectral.md) have vanishing angular first derivatives at the real reference $z_f=-1$ by conjugation. Subtract the reference values and truncate with the relative Taylor bound there. The defect $d_2=\langle|z_f+1|^2\rangle/2$ controls the chord to the single well and hence also all the neighbor chords by the triangle inequality. Choose $2\epsilon<c_0-c$ and apply [Theorem 1](local.md). The rational form applies to rational $c$ by using rational coefficient approximations.

The remaining question is whether the best constant in the truncated lower bound tends to the full ratio $\gamma_2$ as $T\downarrow0$. [Problem 3](../OPEN_PROBLEMS.md#p3)

![Uniform detuning and cost per defect](../figures/dirac-response.png)

For a uniform shift $b\to0$, the half-filled excess is asymptotic to $c_{\rm D}|b|^{3/2}$ with $c_{\rm D}=\zeta(3/2)/(\sqrt2\,\pi^2)\approx0.18716336$. Dividing by $1-\cos b$ gives the dashed asymptote $2c_{\rm D}/\sqrt{|b|}$ on the right. [Finite Bloch diagnostics](../verification/dirac-sites.txt) test the normalizations in (1) and (6). The asymptotic proof uses the full plane heat trace and the uniform estimate (10).
