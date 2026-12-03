# From a relative plane bound to finite minimizers

This appendix gives a common finite-volume argument for the [one-third](third.md) and [one-quarter](global-sos.md) bounds. Section 3 computes the one-third gain on both incommensurate rectangular sequences. The one-quarter square proof in the linked appendix also supplies explicit size and error constants.

## 1. Exponentially accurate localization and exact periods

Let $q\in\{3,4\}$ and let $M,N$ be horizontal and vertical side lengths with $q\mid MN$. Put $V=MN$ and $n=\min(M,N)$. Assume $\max(M,N)\le K n$ with fixed $K$. Denote the sum of the lowest $V/q$ energies by $E$, its minimum over all link phases by $E_*$, and the minimum over the two constant orientations with free twists by $E_U$. Write $d_3=h_3$ as in (1) of the [one-third proof](third.md) and $d_4=G+h$ as in (3) of the [one-quarter proof](global-sos.md). These densities are evaluated on the periodic lift.

**Theorem 5.** There exist $C,c>0$ depending only on $q,K$ such that for all sufficiently large $n$,
$$
 E(A)\ge E_U-Ce^{-cn}
$$
for every link field. Every field with $E(A)\le E_U$ is within $Ce^{-cn}$ in maximum angular link distance of a uniform representative, allowing gauge, twists and orientation. Every minimizer admits a decomposition into such a uniform background and a small real bond increment of periods dividing
$$
 s_x=q/\gcd(q,N),\qquad s_y=q/\gcd(q,M). \tag{1}
$$
In particular all minimizers have the reference flux of a common sign if both sides are multiples of $q$.

**Proof.** Write $\rho=1/q$, $f=f_\mu$, and $e_U$ for the uniform plane energy density. Use the corresponding chemical potential in each application. The input is
$$
 \tau f(H_A)-\tau f(H_U)\ge b d_q,\qquad
 P_3(x)=x^3-6x,\quad P_4(x)=x^4-8x^2+4,
$$
where $b=1/1000$ or $1/2000$. For $T_q$ the four straight transports of length $q$, we have $\|T_q\|\le4$ and
$$
 \tau (P_q(H)-T_q)^2\le B d_q \tag{2}
$$
with $B=24$ or $416$, by [the three-step formula](third.md) and [the four-step estimate](ten-step.md). In particular $|P_q(\mu)|>4$. Uniform finite fields exist by the total flux condition. Their lifts are gauge equivalent on the plane to the standard homogeneous field. Bloch decomposition with respect to the $M,N$ cell gives all twists. The uniform spectral gap persists at each twist by continuity of the finite bands and the gap of the lift. The occupied rank is constant on the twist torus and its mean is $V/q$, hence it is $V/q$ everywhere. Averaging over twists gives $E_U\le Ve_U$.

*First localization without a gap assumption on the competitor.* Choose a fixed small interval about $\mu$ on which $|P_q|\ge4+\epsilon_0$ for some $\epsilon_0>0$. The spectral mass in it is at most $Bd_q/\epsilon_0^2$. Indeed for each eigenvector there the norm of $(P_q(H)-T_q)v$ is at least $\epsilon_0\|v\|$, and one may average over Bloch twists in (2). Let $F$ be the convolution of $f$ with an even smooth probability density supported on $[-\eta,\eta]$, where $[\mu-\eta,\mu+\eta]$ lies inside the chosen interval. Then $F$ satisfies $0\le f-F\le\eta$ by concavity and the Lipschitz bound. The difference is supported within $\eta$ of $\mu$. It vanishes on the reference spectrum. Taking $\eta B/\epsilon_0^2<b/2$ gives
$$
 \tau F(H_A)-\tau f(H_U)\ge b d_q/2 .
$$
For every $p>0$ the degree $n-1$ cosine truncation of $F(4\cos\theta)$ gives a uniform polynomial approximation of error $O_p(n^{-p})$ by integration by parts. Its finite normalized trace equals the plane trace of the lift since a noncontractible path needs at least $n$ steps. The variational principle now gives
$$
 [E(A)-E_U]/V\ge b d_q/2-O_p(n^{-p}). \tag{3}
$$
This argument works on odd tori where the finite bipartite symmetry can fail.

If $E(A)\le E_U$, then $Vd_q$ tends to zero faster than every inverse power of $n$. The nonnegative edge penalties of [the local theorem, §2](local.md) have two isolated zeros with positive definite angular Hessian. Each edge is therefore close to a constant pair of a single sign. Adjacent edges agree in sign at their shared site once the error is small enough. Write the face angles as $\pm2\pi/q+u_f$ with one global sign and $\max |u_f|=O_p(n^{-p})$ for every $p$. The sum of the $u_f$ is a multiple of $2\pi$ and eventually has modulus below $2\pi$, hence is exactly zero. If the flux is constant then all $u_f$ coincide, so $u_f=0$. In particular $E_U$ is the minimum among all constant plaquette fields for large $n$.

Subtract each row mean and integrate the fluctuations horizontally into vertical bonds. Integrate the row means with opposite sign vertically into horizontal bonds. The resulting increment has curl $u$ and maximum norm at most $(2M+N)\max |u_f|$. The remaining flat field consists of a gauge and two twists. Absorb the constant means of the increment into the twists. This gives a real mean-zero increment $a$ with superpolynomially small norm.

*Exponential improvement.* Both the finite matrix and its lift now have a uniform gap about $\mu$ by the operator norm bound for changes of links. In this neighborhood put $Y=(H-\mu)/L$ with fixed $L>4+|\mu|$. At a real uniform background $\|I-Y^2\|\le r<1$ uniformly in size and twists. The same bound with a slightly larger $r<1$ holds for sufficiently small complex increments, continuing reverse links by the opposite exponent, by the row and column sum bounds. On real fields the formula
$$
 f(H)=\tfrac12(H-\mu)\left[I-Y\sum_{j\ge0}\binom{2j}j4^{-j}(I-Y^2)^j\right] \tag{4}
$$
follows from the binomial series for the sign function. Its series defines the analytic continuation of the trace. Terms with $2j+2<n$ have coincident finite and lifted traces. The geometric tail bounds the discrepancy per site by $Ce^{-cn}$, uniformly on this complex neighborhood. In particular (3) improves to $[E(A)-E_U]/V\ge b d_q-Ce^{-cn}$ for competitive fields. The preceding reconstruction turns this into exponential closeness, with smaller $c$ absorbing powers of $n$. The lower bound for all fields follows at once.

*Rigidity under translations.* Take the unnormalized Euclidean norm on positive bonds. At any uniform background the Hessian of the lifted grand energy in total units satisfies
$$
 \mathcal H_\infty(v,v)\ge c_0\|\operatorname{curl} v\|_2^2
$$
for $c_0>0$, by symmetric second differences in the bulk margin and the edge Hessian bound. In the real gap neighborhood the occupied rank is constant and the canonical and grand Hessians agree. By (4) and Cauchy estimates the finite Hessian at zero differs by at most $CVe^{-cn}\|v\|_\infty^2$. At any small real increment $a$ its change from zero is at most $CV\|a\|_\infty\|v\|_\infty^2$ by the same estimates for mixed derivatives on two complex disks. All constants are independent of the number of links because the disks are measured in maximum norm.

The Hessian annihilates gradients by gauge invariance, including mixed terms. On the orthogonal complement of gradients among mean-zero fields, Fourier transformation gives
$$
 \|\operatorname{curl}v\|_2^2\ge4\sin^2(\pi/\max(M,N))\|v\|_2^2 .
$$
At each nonzero wave vector the squared singular value on the transverse line is the sum of the two squared difference symbols. Thus the finite functional is strictly convex modulo gradients along any line of mean-zero increments in the exponentially small ball for large $n$.

Translation by $s_x$ columns changes the vertical cycle of a uniform field by $\exp(\pm2\pi i s_x N/q)=1$, and similarly along $y$. Plaquettes and both cycles determine the gauge class. These translations therefore leave the background fixed up to gauge and act by ordinary translations on the increment. The integers in (1) divide $M,N$ respectively. Translate a minimizing increment by this subgroup and average. All translates are minimizers for the same twists. Strict convexity in the quotient implies that their differences are gradients, so their invariant average is gauge equivalent to the original increment. This proves (1). When $s_x=s_y=1$ the mean-zero average is zero. $\square$

## 2. The one-third alternative on rectangles

Write $M=3a$ after exchanging axes if necessary. If $3\nmid N$ put $N=3k+r$, $r\in\{1,2\}$. Let $P(z)=z^3-6z$ and set
$$
 R+R^{-1}=4\sqrt2-2,\quad 0<R<1,\qquad
 A_1(z)=-2(z^2-3),\qquad A_2(z)=-2z,\qquad c_*=-\sqrt2 .
$$
Define the two positive constants
$$
 C_r=\frac{A_r(c_*)-R A_{3-r}(c_*)}{12\pi\sqrt{3\sqrt2}} .
$$
Indeed $A_1(c_*)=2$, $A_2(c_*)=2\sqrt2$ and $R<1/\sqrt2$. Let $\kappa_3$ be the Hessian of the plane occupied energy density at zero in any unit real mean-zero variation of the three column phases, using the ordinary Euclidean norm on $\mathbb R^3$.

**Theorem 6.** For all sufficiently large bounded-aspect rectangles with $3\mid MN$, every minimizer at one-third filling has uniform face flux if $3\mid M$ and $3\mid N$. On the other rectangles the unrestricted minimum is strictly lower, and
$$
 \frac{E_U-E_*}{MN}
 =\frac{3C_r^2}{4\kappa_3}\frac{R^{2k}}{k^2}\,(1+O(k^{-1})). \tag{5}
$$
Here $\kappa_3$ is well defined and strictly positive. The asymptotic refers to either fixed remainder as $k\to\infty$ with bounded aspect ratio. In particular all sufficiently large compatible squares have uniform minimizing flux. No explicit numerical onset size is asserted.

## 3. Current and optimal gain

For the remaining case, (1) leaves increments of periods $(3,1)$. Horizontal increments have zero mean and are a periodic gradient. In Landau gauge the vertical phases can thus be written as $2\pi j/3+\beta/N+d_j$ with $\sum d_j=0$. The horizontal cycle carries phase $\alpha$. Conjugation deals with the other orientation. The plane Hessian on this two-dimensional subspace is invariant under cyclic permutation of the three columns by translation and a constant gauge shift on the plane. A real symmetric form invariant under rotation by $2\pi/3$ is scalar there. In fact the plane bound gives an explicit curvature. Write $p_j=d_{j+1}-d_j$ with indices modulo three. Then $\sum p_j=0$, $\sum p_j^2=3\|d\|^2$ and $\sum p_jp_{j+1}=-\sum p_j^2/2$. For neighboring deviations $p,q$ from the same well the quadratic part of $H_3$ is $(p^2+pq+q^2)/2$. Vertical neighbors have equal deviations, while horizontal neighbors have consecutive deviations. Averaging over columns and then the two axes gives
$$
 h_3=\tfrac12(3/2+3/4)\|d\|^2+O(\|d\|^3).
$$
Theorem 3 and the convention that the energy quadratic term is $\kappa_3\|d\|^2/2$ yield $\kappa_3\ge9/4000$. By (4) and the mixed derivative estimate of §1 the finite per-site Hessian on these two coordinates is $\kappa_3 I+O(e^{-cn}+\|d\|)$ in operator norm, uniformly in both twists.

At $d=0$ put $u=(2\pi l+\alpha)/a$ and $v=(2\pi m+\beta)/N$ on the horizontal and vertical meshes. The lowest root $z$ solves $P(z)=s=2\cos u+2\cos 3v$. For column $j$ set $w=v+2\pi j/3$. Differentiation of the $3\times3$ characteristic polynomial gives the block current
$$
 \frac{-2\sin w}{P'(z)}(z^2+2z\cos w+2\cos2w-2)
 =\frac{A_1(z)\sin w+A_2(z)\sin2w-2\sin3w}{P'(z)} .
$$
Average this over the meshes and divide by three to obtain the per-site gradient. The last term is independent of $j$ and drops out on projecting to zero mean.

We include the constants in the Fourier estimate. The bottom inverse is analytic off $[s_*,\infty)$, $s_*=4\sqrt2$, since the other critical value involves only the upper two roots. The branch from below has $z<c_*$ and
$$
 (P'(z))^{-1}=\frac{(s_*-s)^{-1/2}}{2\sqrt{3\sqrt2}}+O(1).
$$
Set $\tau(u)=\operatorname{arcosh}((s_*-2\cos u)/2)$ and $D(u)=2\sinh\tau(u)$. For the complex Fourier coefficient $K_{\ell,k}(u)$ of $A_\ell(z)/P'(z)$ in the variable $3v$ we get
$$
 K_{\ell,k}(u)=
 \frac{e^{-k\tau(u)}}{\sqrt{k}}\left(
 \frac{A_\ell(c_*)}{2\sqrt{3\sqrt2}\sqrt{\pi D(u)}}+O(k^{-1})\right). \tag{6}
$$
Indeed in the exterior variable $\zeta=e^{3iv}$ the first cut begins at $\zeta=e^{\tau(u)}$. Near that point $s_*-s=D(u)(1-\zeta e^{-\tau(u)})+O((1-\zeta e^{-\tau(u)})^2)$. The leading inverse square root has coefficients $\binom{2k}{k}4^{-k}$. The jump of the remainder is $O(t^{1/2})$ at relative distance $t$ along the cut, giving $O(k^{-3/2})$ after integration against $(1+t)^{-k-1}$. One can stop at a small fixed relative distance and use the enlarged circle on the complement. Compactness in $u$ makes the estimates uniform. See also the [general band-edge argument](all-denominators.md).

Now $\tau(u)=\tau(0)+u^2/D(0)+O(u^4)$ near its unique minimum modulo $2\pi$, and $e^{-\tau(0)}=R$. For either smooth even weight $b=1$ or $D^{-1/2}$, put $F_k(u)=b(u)e^{-k(\tau(u)-\tau(0))}$. Its circle mean is
$$
 b(0)\frac{\sqrt{D(0)}}{2\sqrt{\pi k}}+O(k^{-3/2}).
$$
Indeed, near zero replacing the weight by $b(0)$ and the exponent by its quadratic part costs at most $C(u^2+ku^4)e^{-cku^2}$ pointwise. Off this neighborhood the error is exponentially small. For any shifted mesh of size $a$ the difference from the integral mean is at most $C a^{-2}\|F_k''\|_{L^1}$, by integrating twice by parts in the Fourier modes divisible by $a$. The derivative norm is $O(\sqrt{k})$, since near zero the integrand is bounded by $C(1+k+k^2u^2)e^{-cku^2}$ and away from zero it is exponentially small. As $a$ is comparable to $k$, the mesh error is also $O(k^{-3/2})$. Apply the weighted estimate to the leading term of (6) and the unweighted one to its absolute remainder. The mesh mean of (6) is consequently
$$
 \frac{A_\ell(c_*)}{4\pi\sqrt{3\sqrt2}}\frac{R^k}{k}(1+O(k^{-1})).
$$
The vertical mesh keeps only multiples of $N$. Multiplying by the sines, the coefficient at $N=3k+r$ is $K_{r,k}-K_{3-r,k+1}$. Higher multiples are $O(R^{2k-1})$ in sum by (6). Therefore the projected per-site gradient is
$$
 g_j=C_r R^k k^{-1}\sin(\beta+2\pi r j/3)+O(R^k/k^2).
$$
The errors are uniform in both twists. The squared norm is $(3/2)C_r^2R^{2k}/k^2(1+O(k^{-1}))$, independent of the leading twist choice.

Finally, at the background twists of any global minimizer the stationarity equation on the mean-zero plane gives $d=-g/\kappa_3+O(R^k/k^2)$ by the integral Hessian formula. Indeed Theorem 5 places the entire segment from zero to $d$ inside an exponentially small ball, so the averaged Hessian differs from $\kappa_3 I$ by $O(e^{-c'k})$. Its gain relative to that background is $\|g\|^2/(2\kappa_3)(1+O(k^{-1}))$ per site. This bounds the gain over the best uniform field from above. Taking $d=-g/\kappa_3$ at any optimal uniform twists gives the matching lower bound by Taylor expansion. This proves (5) without assuming which twists the unrestricted problem selects. $\square$

The [column diagnostic](../tools/check_third_current.py) compares cofactors with eigenprojections and samples both Hessian directions. Its numbers in the [run log](../verification/replay.txt) are consistency checks only. A [direct energy test](../tools/third_gain_review.py) at two mesh offsets and both residues is discussed in the [additional review](third-review.md).
