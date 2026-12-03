# Failure of uniform commensurate flux at every fixed denominator above two

Consider spinless nearest-neighbor hopping of unit modulus on a rectangular square-lattice torus. The density is $1/q$ and the comparison field has flux $2\pi/q$ through every square. Both Wilson loops of the comparison field are free. Total energy is the sum of the lowest $|\Lambda|/q$ eigenvalues. We prove a finite-volume instability with both side lengths diverging at fixed density.

**Theorem 1.** Fix any integer $q\ge3$. There is a sign $s_q\in\{-1,+1\}$ such that for all sufficiently large integers $a$ the torus of sides $qa$ and $n=qa+s_q$ admits a field with strictly lower energy than every uniform $2\pi/q$ field there. The field is obtained by an arbitrarily small perturbation of one column class of an optimal uniform field. The number of particles is $an$, the aspect ratio tends to one, and the lengths differ by exactly one. The complex-conjugate statement holds at negative flux.

At $q=4$ and 45 additional fixed denominators the project also treats equal-sided tori ([square-factor criterion](square-denominators.md)). The theorem here keeps $q$ fixed as $a$ increases. It addresses finite-volume optimization. It does not settle the bulk energy density at any of these fillings. Lieb's published problem singles out $q=4$. The more general density-matching proposal appears in the uniform-field literature. [Lieb's problem](https://web.math.princeton.edu/~aizenman/OpenProblems_MathPhys/9802.OptFlux.html) · [Hasegawa et al.](https://doi.org/10.1103/PhysRevB.41.9174)

## The current at an optimal uniform field

In Landau gauge use a horizontal seam twist $\alpha$ and vertical phases $2\pi x/q+\beta/n$. With $u=(2\pi j+\alpha)/a$ and $v=(2\pi k+\beta)/n$, each block has horizontal cycle hopping one, seam $e^{iu}$, and diagonal $2\cos(v+2\pi x/q)$. Its monic characteristic polynomial is $P(z)-s$, with $s=2\cos u+2\cos(qv)$. Denote its bottom root by $z(s)$. One occupied state per block gives the lowest $an$ eigenvalues. The first band gap is open for rational almost-Mathieu flux $1/q$ and $q\ge3$. The possible central touching for even $q$ leaves this first gap open. We use this classical rational gap theorem only for band separation and the strict branch-point inequality below. [Van Mouche, original study](https://projecteuclid.org/euclid.cmp/1104178315) · [Choi, Elliott and Yui](https://doi.org/10.1007/BF01234419) · [Xu, Cobanera and Ortiz, twisted bands](https://doi.org/10.1103/PhysRevB.104.165140)

For $\gcd(n,q)=1$, the uniform-sector twist rule gives
$$
\cos\alpha=-(-1)^{(q-1)a},\qquad
\cos(q\beta)=-(-1)^{(q-1)n}.
$$
A proof from the Chambers determinant and divided differences is in the [companion appendix](quarter-flux-paper.md). Among the $q$ allowed choices for $\beta$ select one maximizing $\sin\beta$. It is at least $1/2$ for $q\ge3$.

Change the vertical phase by $\epsilon$ precisely on $x=0\bmod q$. Let $C_0(z,v)$ denote the determinant left after deleting column-site zero from $zI-H(u,v)$. This is the length $q-1$ path determinant, independent of the horizontal seam twist. The derivative of the bottom root is
$$
J(u,v)=\frac{-2\sin(v) C_0(z(s),v)}{P'(z(s))}.
\tag{1}
$$
The energy-density derivative is the average of $J$ over the $a n$ blocks divided by $q$. At fixed real $u$, $J$ is real and odd in $v$. Indeed reflection of the path sends $v$ to $-v$. The numerator has a finite sine expansion,
$$
-2\sin v\, C_0(z,v)=\sum_{\ell=1}^{q} A_\ell(z)\sin(\ell v),\qquad
A_{q-1}(z)=-2z. \tag{2}
$$
For the last identity put $\omega=e^{2\pi i/q}$. In the coefficient of $e^{i(q-2)v}$ in the path determinant, the only contribution chooses one diagonal $z$ and $q-2$ highest Fourier terms on the other diagonal sites. Every off-diagonal matching loses at least two powers. The coefficient is $z(-1)^{q-2}(\prod_{j=1}^{q-1}\omega^j)\sum_{j=1}^{q-1}\omega^{-j}=z$. Multiplication by $-2\sin v$ gives $A_{q-1}(z)=-2z$ with the convention (1). In particular only its nonvanishing is needed below.

## Transfer at the first band edge

Set $\sigma=(-1)^{q-1}$. At $s=0$, $P$ has $q$ distinct real roots (an interior multiple root would give nonreal roots on one side). Rolle's theorem gives $q-1$ simple real zeros of $P'$. Let $c$ be the first, and put $x_*=\sigma P(c)$. The first gap gives $x_*>4$: the branch coming from $-\infty$ is monotone in $x=\sigma s$ up to the collision with the next branch at $x_*$. The symmetry $P(-z)=(-1)^qP(z)$ follows by changing sign of the hopping, shifting the vertical phase by $\pi$ and the horizontal seam by $q\pi$. Thus the smallest of the $q-1\ge2$ simple critical points is strictly negative. In particular $A_{q-1}(c)\ne0$.

The bottom inverse, as a function of $x$, is holomorphic off $[x_*,\infty)$. All critical values are real, so in each open half-plane a chosen root continues single-valuedly (polynomial roots stay bounded over compact sets). On the whole real interval $x<x_*$ the leftmost branch is simple, so the upper and lower continuations glue there. At $x_*$ the inverse has a simple square-root point. In particular
$$
\frac{1}{P'(z)}=b(x_*-x)^{-1/2}+O(1),\qquad b\ne0 ,
\tag{3}
$$
with a convergent Puiseux expansion and real $b$ on the approaching interval.

Let $K_{\ell,k}(u)$ be the complex Fourier coefficient at index $k$ in the even real function $A_\ell(z(s))/P'(z(s))$, with $s=2\cos u+2\cos y$ and Fourier variable $y$. Put
$$
\tau(u)=\operatorname{arcosh}((x_*-2\sigma\cos u)/2),\qquad R(u)=e^{-\tau(u)}.
$$
Uniformly for real $u$ and $k\to\infty$,
$$
K_{\ell,k}(u)=\frac{(\sigma R(u))^k}{\sqrt{k}}\left(B(u)A_\ell(c)+O_q(k^{-1})\right),
\tag{4}
$$
where $B(u)=b/\sqrt{2\pi\sinh\tau(u)}$ is continuous and everywhere nonzero. The error is absolute inside the parentheses and covers a vanishing $A_\ell(c)$ as well.

Here are details of the uniform estimate. Write $\zeta=\sigma e^{iy}$ and $x=2\sigma\cos u+\zeta+\zeta^{-1}$. The outer singularity for the lowest branch begins at $\zeta_0=1/R(u)>1$ on the positive real ray. Near it, $x_*-x=2\sinh(\tau(u))(1-\zeta/\zeta_0)+O((1-\zeta/\zeta_0)^2)$. Moving the Fourier contour out through this first singularity gives the coefficient of $(1-\zeta/\zeta_0)^{-1/2}$, namely $\zeta_0^{-k}\binom{2k}k/4^k$. The next discontinuous term is $O((\zeta/\zeta_0-1)^{1/2})$ and contributes $O(\zeta_0^{-k}k^{-3/2})$ by the substitution $t=k(\zeta/\zeta_0-1)$ in the cut integral. Integer powers have no jump. The contour need only extend to $(1+\eta)\zeta_0$ for a fixed small $\eta>0$. Such an $\eta$ works for every $u$ by compactness, the simple critical point, and the uniform positive lower bound on $\sinh\tau$. The rest of the circular contour is then exponentially smaller, uniformly in $u$. This proves (4) without any assumption on the sign of the other spectral gaps. [Flajolet and Odlyzko, singularity analysis](https://algo.inria.fr/flajolet/Publications/FlOd90b.pdf)

## Two adjacent circumferences cannot both lose their first harmonic

Let $b_N(u)$ be the coefficient of $\sin(Nv)$ in (1). For positive $k$ direct multiplication of the Fourier series gives
$$
b_{qk+1}=K_{1,k}-K_{q-1,k+1},\qquad
b_{qk+q-1}=K_{q-1,k}-K_{1,k+1}. \tag{5}
$$
Only indices congruent to $\pm1$ occur in (5). At the unique maximum $u_*$ of $R$ modulo $2\pi$, $\cos u_*=\sigma$. Write $R_*=R(u_*)<1$. The two possible leading factors in (5) are
$$
A_1(c)-\sigma R_*A_{q-1}(c),\qquad
A_{q-1}(c)-\sigma R_* A_1(c).
$$
Simultaneous vanishing would force $(1-R_*^2)A_{q-1}(c)=0$, contradicting (2). Select a nonzero factor once for this $q$. Use $n=qa+1$ for the first choice and $n=qa-1$ for the second ($k=a$ and $k=a-1$, respectively).

For clarity, the horizontal average retains this nonzero factor. Near $u_*$, $\log (R(u)/R_*)=-d_q (u-u_*)^2+O_q((u-u_*)^4)$ with $d_q>0$. The horizontal grid spacing is $2\pi/a$, while the contributing interval has width of order $k^{-1/2}$. The average of (5) is consequently a nonzero real constant times $(\sigma R_*)^k/k$ to leading order. One can see this directly by setting $w=\sqrt k(u-u_*)$: the rescaled spacing tends to zero, the summands on bounded intervals converge uniformly, a uniform Gaussian dominates the tails there, and the complement of a fixed neighborhood is exponentially smaller. The twist shifts the mesh by at most one spacing. For any $N\ge2n$, (2) and (4) give $|b_N(u)|\le C_q R_*^{N/q-1}$; a coefficient comes from at most a fixed number of indices with $|k|\ge N/q-1$.

On the vertical mesh the average of $\sin(Nv)$ vanishes unless $N=hn$, in which case it is $\sin(h\beta)$. The $h=1$ contribution has the nonzero leading order just found, multiplied by $\sin\beta$. The sum of $h\ge2$ is exponentially smaller. The energy derivative in (1) is therefore nonzero for every sufficiently large $a$. Reversing the sign of a sufficiently small perturbation lowers the energy strictly from the globally best uniform representative. The perturbed and unperturbed systems have identical sizes, filling and bond moduli. This proves Theorem 1.

## All rational fluxes and all noncentral band fillings

**Theorem 2.** Fix coprime integers $p_0,q$ with $1\le p_0<q$ and $q\ge3$. At flux $2\pi p_0/q$, fill any $b$ of the lowest bands, $1\le b<q$, with $2b\ne q$. For at least one sign $h=h(p_0,q,b)$, every sufficiently large torus $qa\times(qa+h)$ admits a strictly improving column variation at the optimal uniform twists. In particular, taking $p_0=b$ gives the instability for **every reduced rational filling different from half filling**, at the matching flux of one quantum per particle and for densities strictly between zero and one. The sign and the size threshold may depend on the rational filling. No absolute priority claim is made.

The determinant and the current calculation above hold with $\omega=e^{2\pi i p_0/q}$. This is again a primitive root, and $\prod_{j=1}^{q-1}\omega^j=(-1)^{q-1}$. Consequently (2) still gives $A_{q-1}(z)=-2z$. The rational gap theorem separates the $b$th and $(b+1)$st bands under the stated exclusion. By the filled-band twist rule, the optimal angles now satisfy $\cos\alpha=-(-1)^{(q-b)a}$ and $\cos(q\beta)=-(-1)^{(q-b)n}$. One may again choose $\sin\beta\ge1/2$. At each block write the roots in increasing order for $s\in(-4,4)$ as $z_1(s),\dots,z_q(s)$. The analogues of the functions used in (4) are
$$
 T_\ell(s)=\sum_{j=1}^{b}\frac{A_\ell(z_j(s))}{P'(z_j(s))}.
$$

For completeness, consider analytic continuation of this sum, where individual occupied inverse branches can encounter earlier singularities. The critical points $c_i$ of $P$ are real, simple, and lie between the $i$th and $(i+1)$st roots at $s=0$. All local maxima have values $\ge4$ and all local minima have values $\le-4$, because there are $q$ real roots for every $s\in[-4,4]$. Set $\sigma=(-1)^{q-b}$, $x=\sigma s$ and $x_*=\sigma P(c_b)>4$. The strict inequality uses the gap at the chosen filling. When $s$ increases through the positive real critical values, pairs of real roots disappear at maxima; none can be created because there are no minima there. Decreasing $s$ through negative critical values has the corresponding property for minima. At any such fold the colliding roots come from the two monotone real intervals adjacent to that critical point. Before their own collision they remain real and simple along this ray. Afterward that pair is complex conjugate and cannot collide on the same ray again: every later real critical point is a disappearance of two still-real roots, and no nonreal critical point exists.

It follows that on the entire ray interval $x<x_*$ all colliding pairs belong wholly to the occupied set or wholly to its complement. A pair entirely inside contributes the analytic function
$$
 \frac{1}{2\pi i}\oint_{\Gamma}\frac{A_\ell(w)}{P(w)-s}\,dw
$$
around the two poles together, through the collision as well. The contour can be arbitrarily small around this particular critical point. Simultaneous collisions at other points of the same critical value are treated by disjoint contours. This also shows that the sums continued from the upper and lower half-planes agree on $x<x_*$: each surviving real root continues uniquely, and each complete conjugate pair occurs with both its members. The individual inverses in a nonreal half-plane are single-valued because there are no critical values there. Thus $T_\ell$ is holomorphic in the slit $x$-plane used above.

At $c_b$ exactly one member of the colliding pair is occupied. Its inverse derivative supplies the same leading inverse-square-root singularity (3) times $A_\ell(c_b)$; all other contributions either stay regular or pair off. The parity symmetry of $P$ makes $c_b=0$ possible only at even $q$ with $b=q/2$, already excluded. Hence $A_{q-1}(c_b)\ne0$. Equations (4)–(5), including the noncancellation determinant $1-R_*^2$, the horizontal Gaussian average, and suppression of higher windings apply to $T_\ell$. This proves Theorem 2. The uniform-sector stationarity on equal sides divisible by $q$ below also extends to any of these gapped fillings. [Multi-band numerical checks](../tools/check_band_fillings.py) · [Recorded output](../verification/band-fillings.txt)

## Size of the constructed gain and the equal-side obstruction

In this paragraph take $b=1$. Let $j$ denote the energy-density derivative in (1), including its factor $1/q$. The proof gives $|j|\asymp_q R_*^k/k$ on the selected sequence. The two possible values of the optimizing vertical twist as the parities vary only change this estimate by fixed positive factors. The row norm of the Hamiltonian remainder after subtracting the linear perturbation is at most $\epsilon^2$, since only the two vertical bonds incident to a site can change and $|e^{i\epsilon}-1-i\epsilon|\le\epsilon^2/2$. The old occupied projection gives $e(\epsilon)\le e(0)+j\epsilon+\epsilon^2/q$. Choosing $\epsilon=-qj/2$ yields a density gain of at least $qj^2/4$. The gain in total energy for this trial is of order $R_*^{2k}$: the matching upper bound follows from a uniform bound on the second derivative in a fixed neighborhood of zero by the first-band gap and the occupied-to-empty spectral-projection formula of the [square-torus proof, §5](even-square-flux.md).

The following observation explains why passing from adjacent side lengths to equal sides changes the problem. Whenever **both** side lengths are multiples of $q$, each of the two one-site translations of a uniform field is gauge equivalent to that field at the *same* holonomies. Indeed moving a generating cycle by one row or column multiplies its phase by the flux around the enclosed strip, $e^{\pm2\pi i L_i/q}=1$. The plaquette flux likewise stays fixed. After a gauge change the translated Hamiltonian agrees with the original one. Its gapped occupied projection inherits that symmetry. Edge-energy derivatives are consequently identical on all bonds of each orientation. At an optimal uniform twist the derivative with respect to distributing one twist equally over the parallel edges vanishes. Its nonzero multiple is the common single-edge derivative, so **all individual bond currents vanish**. This proves stationarity against every field variation, without determining the sign of the Hessian. For a square torus at a squarefree denominator, $q\mid L^2$ implies $q\mid L$. Every admissible equal-sided torus at such a denominator has this first-order obstruction.

[Independent numerical replay](../tools/check_near_square.py) · [Recorded checks](../verification/near-square.txt)

## Related work and scope of the priority search

Hasegawa, Hatsugai, Kohmoto, and Montambaux varied a spatially uniform magnetic field at fixed particle density. Tan and Thouless calculated the energy cusp for uniform variations at one-third filling and explicitly tested a spatially nonuniform perturbation at half filling. Shi and Szeto computed the Bloch spectrum for prescribed two-dimensional magnetic modulations at rational background flux. Xu, Cobanera and Ortiz derived the rational-flux spectrum on a torus with general boundary twists. These studies supply distinct ingredients for the comparison of occupied energies here. [Hasegawa et al.](https://doi.org/10.1103/PhysRevB.41.9174) · [Tan and Thouless](https://doi.org/10.1103/PhysRevB.46.2985) · [Shi and Szeto](https://doi.org/10.1103/PhysRevB.56.9251) · [Xu et al.](https://arxiv.org/abs/2107.10393)

Morse and Lubensky obtained modulated phases in a model with a magnetic-field energy $KB^2/2$. Prosko, Lee and Maciejko numerically minimized the energy at fillings $1/4$, $1/3$ and $2/5$ on open squares with plaquette flux restricted to $0$ or $\pi$. Their $2/5$ result is a direct precedent for modulated optimal patterns beyond reciprocal-integer fillings within that discrete model. [Morse and Lubensky](https://doi.org/10.1103/PhysRevB.42.7994) · [Prosko et al., Figs. 5–6](https://arxiv.org/pdf/1708.08507#page=9)

On 3 December 2026 we searched APS, arXiv and publicly indexed GitHub material for commensurate-flux instability, nonuniform flux, finite tori, rational fillings and magnetic boundary twists, including general numerator $b$ in the matched density and flux $b/q$. We located no earlier proof of strict energy lowering below the best continuous uniform-field twists on the near-square sequences treated here, or of the [square-factor criterion on equal-sided tori](square-denominators.md). Unindexed work and earlier numerical observations remain possible.

