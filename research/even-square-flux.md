# Uniform quarter flux fails to minimize the energy on arbitrarily large square tori

## Abstract

Elliott Lieb asked whether a uniform flux of $\pi/2$ minimizes the quarter-filled free-fermion energy on a large periodic square lattice. We disprove exact finite-volume optimality on every sufficiently large square torus of side $L\equiv2\pmod4$. A competing field has an Aharonov–Bohm twist of $\pi/2$ and a two-column modulation of the vertical hopping phases. After optimizing both twists of the uniform field, the twist penalty $\delta$ and the squared energy derivative $j^2$ of the modulation satisfy $j^2/\delta\to 2\sqrt6/\pi>1$. A variational bound then proves strict energy lowering. The gain furnished by this construction vanishes in the thermodynamic limit. A second construction works on every $4a\times n$ rectangular torus with odd $n\ge5$. We also give an independently verifiable rational certificate on the $6\times6$ square.

## 1. The finite problem

On $\Lambda_L=(\mathbb Z/L)^2$, the Hermitian matrix $H$ has unit-modulus entries on nearest-neighbor bonds, zero diagonal and zero elsewhere. The phase on a positive directed bond is the argument of $H_{(x,y),(x+1,y)}$ or $H_{(x,y),(x,y+1)}$. Write

$$
e(H)=L^{-2}\sum_{\ell=1}^{L^2/4}\lambda_\ell(H),\qquad
\lambda_1\le\cdots\le\lambda_{L^2}.
$$

Lieb's 1998 technical statement poses this optimization with periodic boundary conditions and $4\mid|\Lambda|$. A uniform-flux family on a torus includes two independent holonomies. Comparing a competitor to a single arbitrarily chosen pair of twists would leave open the possibility of a better uniform representative. We minimize over both. The earlier flux-phase theorem concerns half filling. Uniform-field calculations and perturbation theory for magnetic lattices give other comparisons under different assumptions. [Lieb's original problem](https://web.math.princeton.edu/~aizenman/OpenProblems_MathPhys/9802.OptFlux.html) · [Lieb's half-filling theorem](https://doi.org/10.1103/PhysRevLett.73.2158) · [Hasegawa et al.](https://doi.org/10.1103/PhysRevB.41.9174) · [Tan and Thouless](https://doi.org/10.1103/PhysRevB.46.2985)

**Theorem.** Put $L=2m$, with $m$ odd. For all sufficiently large such $m$, there exist bond phases on $\Lambda_L$ whose quarter-filled energy is strictly below the minimum over all configurations with uniform plaquette flux $\pi/2$. The same comparison covers uniform $-\pi/2$ by complex conjugation.

The perturbed plaquette fluxes alternate by column between $\pi/2-2\epsilon$ and $\pi/2+2\epsilon$. All elementary squares and both side lengths are the same as in the uniform comparison. At each size the twist and the perturbation amplitude are given explicitly by the finite sums below.

## 2. Exact band reduction and the best uniform competitor

Use a horizontal seam $\exp(i\alpha)(-1)^y$ across $x=L-1\to0$, unit horizontal hoppings elsewhere, and the vertical phase

$$
A_y(x)=\pi x/2+\beta/L+\epsilon(-1)^x .
$$

At zero modulation, all plaquette fluxes equal $\pi/2$ modulo $2\pi$, including across the seam. Every other uniform-quarter-flux field has this form up to a site gauge transformation. In fact its ratio with the zero-twist background is a flat connection. Match the holonomies of the two generating cycles by $\alpha,\beta$; the remaining flat ratio is the gradient of a site phase, seen by integrating from any base vertex.

Fourier modes in $y$ have phase $v=(2\pi l+\beta)/L$ in the vertical hopping. The factor $(-1)^y$ at the seam pairs $v$ and $v+\pi$. Following the first channel across the seam enters the second one, and following it twice returns to the initial one with accumulated phase $2\alpha$. This gives a cycle of length $2L=4m$ with four-periodic diagonal entries: the diagonal potential at $x+L$ equals that at $x$ with $v$ replaced by $v+\pi$, because $L\equiv2\bmod4$. Removing the intermediate seam by a constant phase on the second channel leaves a single end twist $2\alpha$. Fourier transformation by four columns yields $m^2$ four-site blocks indexed by

$$
u_k=\frac{2\pi k+2\alpha}{m},\quad
t_l=2v_l=\frac{2\pi l+\beta}{m},\qquad 0\le k,l<m .
$$

Write $v=t/2$. Each block is a four-site cycle with horizontal seam $e^{iu}$ and diagonal $(A,-B,-A,B)$, where

$$
A=2\cos(v+\epsilon),\qquad B=2\sin(v-\epsilon).
$$

Its characteristic polynomial is

$$
p(z)=z^4-(4+A^2+B^2)z^2+A^2B^2+2-2\cos u. \tag{1}
$$

At $\epsilon=0$ put $C(u)=12+2\cos u$, $w=C(u)+2\cos(2t)$ and $f(w)=-\sqrt{4+\sqrt w}$. The lowest eigenvalue of each block is $f(w)$. Since $8\le w\le16$, the bottom and second bands are separated uniformly: their adjacent edges are $-\sqrt{4+\sqrt8}$ and $-\sqrt{4-\sqrt8}$, respectively. At quarter filling the lowest band is completely occupied, and $e$ equals one quarter of its grid average. In particular, fixed-size derivatives at $\epsilon=0$ are ordinary derivatives of simple band eigenvalues. The Harper reduction is consistent with the established twisted-band solution. [Xu, Cobanera and Ortiz](https://doi.org/10.1103/PhysRevB.104.165140)

For fixed $C$, $f^{(k)}(w)$ has sign $(-1)^k$ for $k\ge1$. Indeed $-f'(w)=w^{-1/2}(4+\sqrt w)^{-1/2}/4$ and successive applications of $-d/dw$ preserve positivity by the product rule. For an $m$-point cosine grid, the numbers $x_i=2\cos((2\pi i+\theta)/m)$ are the roots of $Q_m(x)-s$, where $Q_m(x)=2T_m(x/2)$ is monic and $s=2\cos\theta$. At $-2<s<2$ they are simple. Thus

$$
\frac{d}{ds}\sum_i g(x_i)=\sum_i\frac{g'(x_i)}{Q_m'(x_i)}
=\frac{g^{(m)}(\xi)}{(m-1)!}
$$

for an intermediate $\xi$, by the divided-difference mean-value theorem. In each of our two directions $g$ is a translate of $f$. Since $m$ is odd, the uniform energy is strictly decreasing in $2\cos(2\alpha)$ and in $2\cos(2\beta)$ separately. In the vertical direction multiplication by two permutes the $m$ grid residues, giving the effective angle $2\beta$. Continuity handles the endpoints. The global uniform minimum is consequently attained at $(\alpha,\beta)=(0,0)$.

## 3. A twist penalty and an alternating-column current

Keep $\alpha=0$. Write $\delta_m=e(0,\pi/2,0)-e(0,0,0)$ and $j_m=\partial_\epsilon e(0,\pi/2,\epsilon)|_{\epsilon=0}$, with arguments ordered as $(\alpha,\beta,\epsilon)$. At zero modulation, differentiation of (1) gives $p_\epsilon=8\sin t\,(z^2-2)$. Implicit differentiation at $z=f(w)$ yields

$$
\partial_\epsilon z=\sin t\,h(w),\qquad
h(w)=\frac{2(2+\sqrt w)}{\sqrt{4+\sqrt w}\sqrt w}. \tag{2}
$$

For $K=f,h$ write

$$
c_k^K(C)=\frac1{2\pi}\int_0^{2\pi} K(C+2\cos y)e^{-iky}\,dy,\qquad
\bar c_k^K=\frac1m\sum_{i=0}^{m-1} c_k^K(C(2\pi i/m)).
$$

These coefficients are real and even in $k$. The uniform Fourier series converge absolutely. Vertical grid averaging with $y=2t$ selects frequencies divisible by $m$ because $m$ is odd. The phase retained for the term at index $bm$ is $e^{2ib\beta}$. Consequently

$$
\delta_m=-\sum_{\substack{b\ge1\\b\ {\rm odd}}}\bar c_{bm}^{f}. \tag{3}
$$

Put $p=(m-1)/2$. For the current, $\sin t\,e^{2ikt}$ selects indices where $2k+1$ or $2k-1$ is a multiple of $m$. Pairing conjugate terms gives the exact formula

$$
j_m=\frac14\sum_{\substack{b\ge1\\b\ {\rm odd}}}
\sin(b\pi/2)\big(\bar c_{(bm-1)/2}^{h}-\bar c_{(bm+1)/2}^{h}\big). \tag{4}
$$

Only the first odd multiple contributes to the leading order of either expression.

## 4. Fourier tails on the finite horizontal grid

Define $D(x)=\sqrt{x^2-4}$ and $r(x)=(x-D(x))/2$. Put $D=D(10)=\sqrt{96}$ and $r=r(10)=5-\sqrt{24}$. For $m\to\infty$ and $k/m$ tending to a finite strictly positive constant,

$$
\bar c_k^h\sim\frac{(-r)^k}{\pi k},\qquad
\bar c_k^f\sim\frac{D(-r)^k}{16\pi k^2}. \tag{5}
$$

Here $a_k\sim b_k$ means $a_k/b_k\to1$, including the indicated parity sign.

*Proof.* Use principal square roots and continue $K(w)$ off $(-\infty,0]$. With $z=e^{iy}$ the variable is $w=C+z+1/z$. Outside the unit circle its negative real cut is the ray $z\le-1/r(C)$. Opening the Fourier coefficient contour outwards around that cut gives for $k\ge1$

$$
c_k^K(C)=\frac{(-1)^k}{\pi}\int_0^\infty
\frac{-\operatorname{Im}K(-s+i0)}{D(C+s)}\,r(C+s)^k\,ds. \tag{6}
$$

Indeed at $z=-a$ on the upper lip, $s=a+1/a-C$, $a^{-1}=r(C+s)$ and $da/a=ds/D(C+s)$. The sign in (6) includes the factor from $z^{-k}$. The outer circular remainder vanishes: $f=O(|w|^{1/4})$ and $h=O(|w|^{-1/4})$ at infinity. The lower endpoint singularity in $h$ is integrable. This also proves absolute convergence and yields a uniform $\lvert c_k^K(C)\rvert\le B r^k$ for $10\le C\le14$ and $k\ge1$, by pulling out $r^{k-1}$ and bounding the remaining integral with one factor $r(C+s)$.

Near $s=0$, the two negative imaginary parts are respectively

$$
-\operatorname{Im}h(-s+i0)=2s^{-1/2}+O(s^{1/2}),\qquad
-\operatorname{Im}f(-s+i0)=s^{1/2}/4+O(s^{3/2}). \tag{7}
$$

For the horizontal average in (6), the unique maximum of $r(C(u)+s)$ occurs at $(u,s)=(\pi,0)$. If the right side of (7) is $b s^\nu(1+O(s))$, then its contribution to $\bar c_k^K$ is asymptotic to

$$
(-r)^k\,\frac{bD^{\nu+1/2}\Gamma(\nu+1)}{2\pi^{3/2}}\, k^{-\nu-3/2}. \tag{8}
$$

Here are details including the changing finite grid. Let $y=\sqrt{k}(u-\pi)$ and $t=ks$. Since $(\log r)'(x)=-1/D(x)$ and $C(\pi+v)=10+v^2+O(v^4)$, the kernel power divided by $r^k$ converges on bounded rescaled sets to $\exp[-(y^2+t)/D]$. On a fixed small rectangle about $(\pi,0)$ it is bounded by $\exp[-c(y^2+t)]$ with $c>0$. The rescaled horizontal grid spacing is $2\pi\sqrt{k}/m\to0$. Its Gaussian majorant has uniformly bounded sums after multiplication by the grid spacing, with tails tending uniformly to zero (bound the decreasing tails by an integral and one grid interval). The rescaled vertical integral is dominated by a constant times $t^\nu e^{-ct}$; both exponents in (7) exceed $-1$. Thus normalized grid sums and integrals converge by a Riemann-sum argument on bounded sets and the stated tail bounds. Outside the small rectangle, $r(C(u)+s)\le r-\eta$ for some $\eta>0$. Keeping one kernel power inside the integral as in the preceding uniform estimate makes the discarded part exponentially smaller. The limiting Gaussian integral is $\sqrt{\pi D}$, and $\int_0^\infty t^\nu e^{-t/D}dt=D^{\nu+1}\Gamma(\nu+1)$. The factors $D^{-1}$, $1/\pi$ and $1/(2\pi)$ from (6) and the normalized horizontal grid give (8). Substituting $(b,\nu)=(2,-1/2)$ and $(1/4,1/2)$ proves (5). ∎

## 5. Strict descent on the square

The bounds following (6) make the $b\ge3$ parts of (3) and (4) $O(r^{3m})$ and $O(r^{(3m-1)/2})$, respectively, uniformly in $m$. Equation (5) therefore gives

$$
\delta_m\sim\frac{D r^m}{16\pi m^2},\qquad
j_m\sim\frac{(1+r)(-r)^p}{4\pi p}.
$$

Since $r+r^{-1}=10$ and $p=(m-1)/2$,

$$
\frac{j_m^2}{\delta_m}\longrightarrow
\frac{4(1+r)^2}{\pi Dr}=\frac{2\sqrt6}{\pi}>1. \tag{9}
$$

For any real $\epsilon$, the operator norm of $H(\epsilon)-H(0)-\epsilon H'(0)$ at the comparison twist $(0,\pi/2)$ is at most $\epsilon^2$. Only the two vertical entries in each row can change, and the scalar phase remainder is bounded by $\epsilon^2/2$. Take the old occupied projection as a trial projection of rank $L^2/4$. Ky Fan's variational principle gives

$$
e(0,\pi/2,\epsilon)\le e(0,\pi/2,0)+\epsilon j_m+\epsilon^2/4.
$$

The explicit choice $\epsilon=-2j_m$ improves the energy relative to the optimal uniform state by at least $j_m^2-\delta_m$. This is positive for all sufficiently large odd $m$ by (9), proving the theorem.

For this specific competitor, the gain per site is of order $r^m/m^2$ and the total gain is of order $r^m$. To see the matching upper bound, write $g_0=\sqrt{4+\sqrt8}-\sqrt{4-\sqrt8}>0$ for the lower bound on the uniform band gap. Since $\|H(\epsilon)-H(0)\|\le2|\epsilon|$, Weyl's inequality gives an occupied-to-unoccupied gap of at least $g_0/2$ throughout $|\epsilon|\le g_0/8$. Along this path $\|H'\|,\|H''\|\le2$ by the absolute row-sum bound. For the sum of occupied eigenvalues the second derivative consists of the occupied trace of $H''$ and the terms $2|\langle i|H'|b\rangle|^2/(\lambda_i-\lambda_b)$ with $i$ occupied and $b$ unoccupied. This follows by differentiating the gapped spectral projection; degeneracies within either group do not enter the denominators. The sum over $b$ of the numerators before the factor 2 is at most $\|H'\|^2$ per occupied $i$. Dividing by $L^2$ gives $|e''|\le(2+16/g_0)/4$, uniformly in size. Taylor's theorem and $\epsilon=-2j_m\to0$ now bound the gain from above by a constant times $j_m^2$. Its lower bound $j_m^2-\delta_m$ is a positive asymptotic multiple of $r^m/m^2$ by (9). Multiplication by $L^2=4m^2$ proves the total-energy statement. These rates describe the displayed competitor. The thermodynamic global minimizer and the optimum on squares with $4\mid L$ are undetermined by this proof. ∎

![Alternating trial flux and finite-size comparison of the current squared with the twist cost](../figures/square-flux.png)

*Figure 1. An alternating flux perturbation beats the optimized uniform state.* On squares of side $2m$ with $m$ odd, the ratio of squared current to twist cost tends to $2\sqrt6/\pi>1$. Thus the trial field lowers the total energy by order $(5-\sqrt{24})^m$ for sufficiently large odd $m$. The points are finite Bloch sums and the dashed line is the limit in (9). [Figure source](../tools/plot_square_flux.py)

## 6. Finite certificate and interpretation

For $L=6$, use horizontal twist zero and vertical seam $i$ relative to the uniform Landau background. Choose $\exp(i\epsilon)=(4095+128i)/4097$. Every entry of both Hamiltonians is a Gaussian rational. Exact finite-matrix arithmetic encloses the energy-density gain strictly between $33847/301989888$ and $529/4718592$. The certificate can be rerun with the accompanying script. [Square certificate](../tools/verify_six_square.py)

The mechanism is that a boundary twist incurs an energy cost involving the $m$th Fourier coefficient of the occupied band, while a staggered plaquette modulation couples to the $(m\pm1)/2$ coefficients of the current. Their decay exponents match after squaring the current. The prefactor comparison in (9) then determines the sign. On infinite-volume averaging the first-order current cancels. This result refutes the conjectured exact optimizer in the finite-torus formulation. A thermodynamic question comparing limiting energies per site requires a different argument. The complementary odd-circumference result and the uniform-sector twist rule at other rational fluxes are proved separately. [Rectangular tori and rational-flux twist rule](quarter-flux-paper.md)

## 7. The instability persists at every positive hopping anisotropy

**Corollary.** On a square torus let the two directions have constant hopping magnitudes $t_x,t_y>0$. For each fixed ratio, every sufficiently large side $L\equiv2\bmod4$ admits a field improving on uniform quarter flux.

*Proof.* Exchange the axes if necessary and choose energy units so that the weaker, vertical hopping equals one and the horizontal hopping is $x\ge1$. (Exchanging axes reverses the orientation of a plaquette; complex conjugation restores the chosen sign of flux.) Define

$$
B_0=2(1+x^2),\quad C_x(u)=B_0^2-2(x^4+1)+2x^4\cos u,\quad
C_*=C_x(\pi)=2+8x^2,\quad D_*=\sqrt{C_*^2-4},\quad r_*=r(C_*).
$$

In (1) the coefficient of $z^2$ becomes $-(4x^2+A^2+B^2)$ and the last two terms become $2x^4(1-\cos u)$. Set $w=C_x(u)+2\cos2t$. The bottom band and derivative functions are now

$$
f_x(w)=-\sqrt{B_0+\sqrt w},\qquad
h_x(w)=\frac{2(2x^2+\sqrt w)}{\sqrt{B_0+\sqrt w}\sqrt w}.
$$

The band remains separated since $C_*>2$. In either direction positive rescaling of the cosine nodes preserves the divided-difference sign, so the best uniform twists are unchanged. The first terms of the cut densities $-\operatorname{Im}h_x(-s+i0)$ and $-\operatorname{Im}f_x(-s+i0)$ have coefficients $4x^2/\sqrt{B_0}$ and $1/(2\sqrt{B_0})$, respectively, with the same powers $s^{-1/2}$ and $s^{1/2}$ as in (7). Since $C_x(\pi+v)=C_*+x^4v^2+O(v^4)$, the horizontal Gaussian integral in (8) gains a factor $x^{-2}$. Thus the coefficient equivalents are

$$
\bar c_k^{h_x}\sim\frac{2}{\pi\sqrt{B_0}}\frac{(-r_*)^k}{k},\qquad
\bar c_k^{f_x}\sim\frac{D_*}{8\pi x^2\sqrt{B_0}}\frac{(-r_*)^k}{k^2}.
$$

Equations (3) and (4) and $r_*+r_*^{-1}=C_*$ give

$$
\lim_{m\to\infty,\ m\ {\rm odd}}\frac{j_m^2}{\delta_m}
=\frac{4x}{\pi}\sqrt{\frac{1+2x^2}{1+x^2}}
\ge\frac{2\sqrt6}{\pi}>1 .
$$

Only the unit vertical bonds are perturbed, so the same variational remainder $\epsilon^2/4$ applies. This proves the corollary for each fixed $x$, with a possible $x$-dependent size threshold. ∎
