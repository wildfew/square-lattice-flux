# Odd circumference destabilizes uniform quarter flux on finite square-lattice tori

## Abstract

Lieb asked whether a flux of $\pi/2$ through each elementary square minimizes the sum of the lowest quarter of the hopping eigenvalues. We give a negative answer to exact finite-volume optimality on rectangular quotients of the square lattice. On every $4a\times n$ torus with odd $n\ge5$, a period-four modulation strictly lowers the energy below the minimum over all uniform-quarter-flux configurations, including all boundary twists. Both side lengths can diverge at fixed limiting aspect ratio one. The sign of the first variation follows from sampling a positive Stieltjes mixture of Poisson kernels at the roots of unity. Its magnitude per site decays exponentially with the odd circumference. The [all-period supporting inequality](global-sos.md) proves optimality of the uniform bulk energy density. A companion paper treats even squares of side $2\bmod4$ by comparing a twist penalty with the squared modulation current. [Even-square theorem](even-square-flux.md)

## 1. Magnetic flux and the finite-volume question

Let $L=4a$, $a\ge1$, and let $n\ge5$ be odd. The vertices are $(x,y)\in\mathbb Z/L\times\mathbb Z/n$. Each directed nearest-neighbor hopping has modulus one and the reverse hopping is its conjugate. Set $E(H)=\sum_{j=1}^{Ln/4}\lambda_j(H)$, where eigenvalues are in increasing order, and $e=E/(Ln)$. We take positive hopping amplitudes before inserting phases. The original problem allows arbitrary Hermitian nearest-neighbor phases.

Every configuration with oriented plaquette flux $+\pi/2$ can, by a change of site phases, be written with vertical bond phase $\pi x/2+\phi_y/n$ and unit horizontal hoppings except for a seam with phase $\phi_x$. Indeed, the ratio of two configurations with equal plaquette flux is flat. Match its holonomies on two generating cycles by seam twists, then integrate this flat ratio along paths from one fixed vertex. Trivial holonomies make the result independent of the path. Complex conjugation treats uniform flux $-\pi/2$.

The uniform-field calculations of Hasegawa et al. compare different uniform flux densities. Lieb's 1994 theorem permits nonuniform phases at half filling. His separately posed 1998 question concerns quarter filling. Morse and Lubensky considered modulated fields in a model admitting an additional magnetic field energy. Exact solutions for twisted Harper bands supply the background for the finite-volume dispersion used below. The claim here compares a modulated field with the best uniform-quarter-flux state on the same torus at zero magnetic field cost. [Hasegawa et al. (1990)](https://doi.org/10.1103/PhysRevB.41.9174) · [Lieb (1994)](https://doi.org/10.1103/PhysRevLett.73.2158) · [Lieb's problem (1998)](https://web.math.princeton.edu/~aizenman/OpenProblems_MathPhys/9802.OptFlux.html) · [Morse and Lubensky (1990)](https://doi.org/10.1103/PhysRevB.42.7994) · [Xu, Cobanera and Ortiz (2021)](https://arxiv.org/abs/2107.10393)

**Theorem 1.** On each torus above, the minimum of $E$ over all bond phases is strictly below its minimum over uniform-quarter-flux configurations. In particular, take the positive-flux minimizer with $\phi_y=0$ and $\phi_x=0$ for odd $a$, $\phi_x=\pi$ for even $a$. Change the vertical bond phases to

$$
A_y(x)=\frac{\pi x}{2}+\epsilon\sin\frac{\pi x}{2}.
$$

Write $n=4d+1$ or $4d+3$. At $\epsilon=0$ the derivative of $e$ has strict sign $(-1)^d$, for every horizontal twist. Choosing $\epsilon$ sufficiently small of opposite sign gives the strict comparison. The plaquette fluxes repeat as $(\pi/2+\epsilon,\pi/2-\epsilon,\pi/2-\epsilon,\pi/2+\epsilon)$, with their sum retained over each horizontal period.

## 2. Minimizing the two boundary twists at uniform flux

Fourier transformation in $y$ gives $v=(2\pi j+\phi_y)/n$, $0\le j<n$. Translation by four columns gives $u=(2\pi k+\phi_x)/a$, $0\le k<a$. The resulting block is the unit-hopping four-site cycle with seam $e^{iu}$ and diagonal entries

$$
(A,-B,-A,B),\qquad A=2\cos v,\quad B=2\sin v.
$$

Expanding its determinant gives

$$
p(z)=z^4-8z^2+4-2\cos u-2\cos4v. \tag{1}
$$

The lowest eigenvalue of each block is

$$
F(s)=-\sqrt{4+\sqrt{12+s}},\qquad s=2\cos u+2\cos4v.
$$

These $an$ lowest eigenvalues lie below every second band eigenvalue. In fact the bottom band lies below or at $-\sqrt{4+\sqrt8}$, while band two lies above or at $-\sqrt{4-\sqrt8}$. Thus $e$ equals one quarter of their average, with an open gap at the Fermi level. All finite-volume derivatives below can be taken block by block.

**Sampling lemma.** If a smooth function $f$ on $[-2,2]$ has strictly signed $f^{(m)}$, the derivative of $\sum_{k=0}^{m-1}f(2\cos((2\pi k+\theta)/m))$ with respect to $t=2\cos\theta$ on $(-2,2)$ has that same sign. The nodes are the simple roots of the monic polynomial $Q_m(x)-t$, where $Q_m(x)=2T_m(x/2)$ and $T_m$ is the Chebyshev polynomial. Differentiation gives $\sum_i f'(x_i)/Q_m'(x_i)$, the order-$(m-1)$ divided difference of $f'$. By polynomial interpolation and repeated Rolle's theorem it equals $f^{(m)}(\xi)/(m-1)!$ for some interior $\xi$ (with the single-node interpretation for $m=1$). Continuity includes the endpoints in comparisons.

For $k\ge1$, $\operatorname{sign} F^{(k)}(s)=(-1)^k$. Indeed $-F'(s)=\tfrac14(12+s)^{-1/2}(4+\sqrt{12+s})^{-1/2}$. Applying $-d/ds$ to $(12+s)^{-b}(4+\sqrt{12+s})^{-c}$ produces a positive sum of terms of the same form when $b,c>0$. The sampling lemma now gives strict twist monotonicity conditionally in each coordinate. In $u$, the minimizing value is $\cos\phi_x=(-1)^{a+1}$. In $4v$, multiplication by four permutes residues modulo the odd integer $n$, hence the minimizing value is $\cos(4\phi_y)=1$. The two conditional minima are independent of the other twist. In particular the representative in Theorem 1 realizes the uniform-sector minimum.

## 3. The first variation

At $\epsilon=0$, the derivative of the four-site block has diagonal $(0,-2\cos v,0,-2\cos v)$. For its simple lowest eigenvalue $z=F(s)$, the weight on the two odd columns is the sum of the corresponding principal cofactors of $zI-H$, divided by $p'(z)$. Deleting either of the odd sites leaves a three-site path. The two minors sum to $2z(z^2-A^2-2)$, while $p'(z)=4z(z^2-4)$. First-order perturbation theory and (1) therefore give

$$
\partial_\epsilon z\big|_0
=-\cos v+\frac{\cos v+\cos3v}{\sqrt{C+2\cos4v}},
\qquad C=12+2\cos u\in[10,14]. \tag{2}
$$

For $\phi_y=0$ the first term in (2) sums to zero. It suffices to sign the remaining $n$-point average for each $C$.

**Aliasing lemma.** For every $C>2$ and $n=4d+1$ or $4d+3$, $n\ge5$, the average

$$
D_n(C)=\frac1n\sum_{j=0}^{n-1}\frac{\cos v_j+\cos3v_j}{\sqrt{C+2\cos4v_j}},
\qquad v_j=2\pi j/n,
$$

has strict sign $(-1)^d$.

*Proof.* Use $w^{-1/2}=\pi^{-1}\int_0^\infty t^{-1/2}(w+t)^{-1}\,dt$. For $h=C+t$ set $r=(h-\sqrt{h^2-4})/2\in(0,1)$ and $x=-r$. The absolutely convergent Poisson expansion reads

$$
\frac1{h+2\cos4v}=\frac1{\sqrt{h^2-4}}\sum_{\ell\in\mathbb Z}x^{|\ell|}e^{4i\ell v}.
$$

For $b=1,3$ the finite average against $\cos(bv)$ picks the residue classes $4\ell\equiv\pm b\pmod n$. Their contributions are equal by evenness; either residue $k$ with $1\le k<n$ gives $(x^k+x^{n-k})/(1-x^n)$. The two residues can be represented up to sign by $d,d+1$. If $n=4d+1$, then $4d\equiv-1$ and $4(d+1)\equiv3$. If $n=4d+3$, then $4d\equiv-3$ and $4(d+1)\equiv1$. The combined weight is

$$
\frac{(1+x)x^d(1+x^{n-2d-1})}{1-x^n}. \tag{3}
$$

Here $1+x>0$, $1-x^n>0$, and $n-2d-1$ is even. Thus each integrand has the same strict sign $(-1)^d$, proving the lemma. The integrals converge because $C>2$. ∎

Consequently $e'(0)=(4a)^{-1}\sum_k D_n(12+2\cos u_k)$ has the stated sign for every horizontal twist. Differentiability and the uniform-sector minimum from Section 2 prove Theorem 1. ∎

## 4. Size of the effect and scope

**Corollary 2 (explicit competitor).** Put $m_n=1/(480\cdot15^d)$. At a minimizing uniform twist, the size-dependent choice $\epsilon=-2(-1)^d m_n$ lowers the energy per site by at least $m_n^2$.

*Proof.* In the Stieltjes integral for (3) restrict $t$ to $[0,1]$. Then $10\le h\le 15$, $1/15<r=2/(h+\sqrt{h^2-4})<1/2$ and $1/\sqrt{h^2-4}>1/15$. The factor $(1-r)(1+r^{n-2d-1})/(1+r^n)$ exceeds $1/4$. Integration gives $|D_n(C)|>15^{-d}/(30\pi)$ and hence $|e'(0)|>15^{-d}/(120\pi)>m_n$. For every $\epsilon$, the operator norm of $H(\epsilon)-H(0)-\epsilon H'(0)$ is at most $\epsilon^2$ by the absolute row-sum bound: only two vertical bonds per site can change, with remainder at most $\epsilon^2/2$ apiece. Using the old occupied projection as a variational trial state yields $e(\epsilon)\le e(0)+\epsilon e'(0)+\epsilon^2/4$. Substitution proves the corollary. ∎

For the physical $C\ge10$ in (2), $r\le r_0=5-\sqrt{24}<0.102$. The absolute value of the fraction (3) is at most $2r_0^d$ since $n$ is odd and $n-2d-1$ is even. Also $1/\sqrt{(C+t)^2-4}\le1/(C+t-2)$. Inserting these estimates into the Stieltjes integral yields

$$
0<|e'(0)|\le\frac{(5-\sqrt{24})^d}{2\sqrt8}.
$$

Taking $n=4a+1$ yields arbitrarily large nearly square two-dimensional tori. Each is a rectangular quotient of the square lattice with an odd winding cycle. A square torus with admissible side length has even side length and no such cycle. In the continuous Brillouin-zone average, the numerator of (2) reverses sign under $v\mapsto v+\pi$ and its denominator is invariant. The first variation then vanishes exactly. A nonzero gain in limiting energy density would require a separate argument. A different finite-volume instability on even squares is established in the companion paper. [Square-torus analysis](even-square-flux.md)

## 5. Reproducibility and originality boundary

Tan and Thouless developed perturbation theory for deviations from a uniform field. Their abstract explicitly locates their calculation of stability against a spatially nonuniform field at half filling. Prosko, Lee and Maciejko studied flux patterns with a discrete gauge group, which admits only $0$ or $\pi$ flux. Neither comparison supplies the continuous quarter-flux variation considered here. [Tan and Thouless (1992)](https://doi.org/10.1103/PhysRevB.46.2985) · [Prosko, Lee and Maciejko (2017)](https://arxiv.org/abs/1708.08507)

The independent finite-difference and Bloch checks below can be run from the repository root. The numerical derivative corroborates the exact sign argument. The hand proof supplies the finite-torus result; the Lean fragment checks the algebraic sign factor and its two residue families.

```sh
python tools/flux_witness.py
lean research/FluxSign.lean
```

The literature search on 2026-12-03 included the IAMP formulation, uniform-field energy calculations, modulated-flux studies, and exact twisted Harper dispersions. These sources supply the model and several ingredients. None of the opened primary texts identified here states the all-odd-circumference strict energy comparison in Theorem 1. This is a limited priority search.

## Appendix. Anisotropic hopping

The strict comparison in Theorem 1 and its twist minimizers hold for all constant positive horizontal and vertical hopping magnitudes $t_x,t_y$. To see this, the cyclic block has off-diagonal magnitudes $t_x$, $A=2t_y\cos v$, $B=2t_y\sin v$. Its determinant is

$$
z^4-4(t_x^2+t_y^2)z^2+2(t_x^4+t_y^4)-2t_x^4\cos u-2t_y^4\cos4v .
$$

Set $D=2(t_x^2+t_y^2)$ and $C(u)=D^2-2(t_x^4+t_y^4)+2t_x^4\cos u$. Its minimum over $u$ is $2t_y^4+8t_x^2t_y^2>2t_y^4$. The bottom eigenvalue is $-\sqrt{D+\sqrt{C(u)+2t_y^4\cos4v}}$. The same divided-difference argument applies in each direction, since scaling the Chebyshev nodes by a positive constant preserves the derivative signs. The positive minimum of the inner square root separates the lowest band from the second. The two odd-column minors now sum to $2z(z^2-A^2-2t_x^2)$. Differentiation gives

$$
-t_y\cos v+t_y^3\frac{\cos v+\cos3v}{\sqrt{C(u)+2t_y^4\cos4v}} .
$$

Its vertical-grid mean is $t_y D_n(C(u)/t_y^4)$, whose sign is fixed by the aliasing lemma. Thus the finite-volume instability holds for every positive ratio $t_x/t_y$.

## Appendix. A twist rule at every rational flux and filled-band index

The twist minimization in Section 2 has a broader form. Take uniform flux $2\pi p/q$, $q\ge2$, $\gcd(p,q)=1$, positive $t_x,t_y$, and a torus of sides $qa,n\ge3$. Fill $r$ of the $q$ bands, $1\le r<q$. Put $g=\gcd(n,q)$ and $b=n/g$. Within the fixed uniform-flux sector the minimizing twists are exactly those satisfying

$$
\cos\phi_x=-(-1)^{(q-r)a},\qquad
\cos((q/g)\phi_y)=-(-1)^{(q-r)b}. \tag{4}
$$

Here the positive-hopping sign convention is the one used throughout. This sector-specific parity rule makes no comparison between different plaquette fields. Related parity effects in a single interacting ring have been studied independently. [Nakano (2000)](https://arxiv.org/abs/math-ph/0006022)

*Proof.* The $q$-column Harper block has characteristic polynomial $P(z)-s$, $P$ monic and

$$
s=2t_x^q\cos u+2t_y^q\cos(qv).
$$

This is the Chambers relation. For completeness, the determinant in the horizontal seam variable contains only a constant and the two complete directed cycles, contributing $-2t_x^q\cos u$. Conjugation by cyclic translation of the columns makes the diagonal-phase dependence periodic in $v$ with period $2\pi/q$. Its degree is at most $q$ in $e^{iv}$, and only the product of all diagonal entries can produce degree $\pm q$. Its coefficient at either extreme is $(-1)^q e^{i\pi p(q-1)}t_y^q=-t_y^q$. The same formula for $q=2$ follows by adding the two parallel horizontal hoppings in a two-column block. [Twisted Harper spectra](https://doi.org/10.1103/PhysRevB.104.165140)

Write $S_r(s)$ for the sum of the $r$ lowest roots of $P(z)-s$. Every real $s$ in the full attainable interval has only real roots by Hermiticity. Throughout its interior the roots are simple: at a critical point of multiplicity at least two, a sufficiently small shift to one side gives nonreal roots locally. Rolle's theorem separates neighboring root branches by the fixed critical points of $P$. Hence the occupied energy is the sum of $S_r$ over all blocks, also when adjacent bands touch at an endpoint.

For every $k\ge1$ one has

$$
\operatorname{sign} S_r^{(k)}(s)=(-1)^{(q-r)k}
$$

in the interval interior. Indeed $S'_r$ is the sum of residues of $1/(P(z)-s)$ at the leftmost $r$ roots, by implicit differentiation. A fixed contour separating these roots locally gives $S_r^{(k)}$ as $(k-1)!$ times the corresponding sum of residues of $(P(z)-s)^{-k}$. List the ordered roots as $z_1<\cdots<z_q$. This residue sum is the Hermite divided difference of $h(z)=\prod_{j>r}(z-z_j)^{-k}$ at $z_1,\ldots,z_r$, each repeated $k$ times. The identity follows by first using distinct nodes and then coalescing them, or by taking the contour integral directly. On the occupied interval, $(-1)^{(q-r)k}h(z)=\prod_{j>r}(z_j-z)^{-k}$ has strictly positive derivatives of every order. The generalized mean-value theorem for divided differences, including repeated nodes, gives the claimed strict sign.

For fixed $qv$, Section 2's sampling lemma therefore fixes the sign of the derivative of the $u$ sum with respect to $2\cos\phi_x$ as $(-1)^{(q-r)a}$. For fixed $u$, the $qv$ grid consists of $b$ nodes repeated $g$ times with effective twist $(q/g)\phi_y$. Its sign is $(-1)^{(q-r)b}$. On open intervals in the scanned twist, all nodes in that coordinate are interior, so endpoint band touching causes no derivative singularity there. Continuity handles the endpoints. Choosing either minimizing endpoint separately proves (4). ∎
