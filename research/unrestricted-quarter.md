# What a reverse inequality for all bond phases would imply

Let $V=L^2$, $N=V/4$, and let $E_*(L)$ be the minimum **total** energy over all unit-modulus bond fields. Let $E_U(L)$ be the corresponding uniform-quarter-flux minimum, including its two holonomies. Write $\Delta_L=E_U(L)-E_*(L)$. The proposed bound is $\Delta_{2m}\le C r^m$ for odd $m$ with $r=5-\sqrt{24}$. A natural gauge-invariant distance for the proposed rigidity is
$$
D(A)=\min_{s=\pm1}\max_{\text{plaquettes }p}
  |e^{i\Phi_p(A)}-e^{is\pi/2}|.
$$
It allows both orientations and all holonomies. This note gives exact unrestricted reductions. The [global proof](global-sos.md) supplies the exponential upper bound and localization of every minimizer.

## Eliminate every bond phase exactly

Let $\mathcal P_N$ be the Grassmannian of orthogonal rank-$N$ projections on the site space. For each choice of one orientation per edge,
$$
E_*(L)=-2\max_{P\in\mathcal P_N}\sum_{\langle xy\rangle}|P_{yx}|. \tag{1}
$$
Indeed the sum of the lowest $N$ eigenvalues is the minimum of $\mathrm{Tr}(PH)$ over $\mathcal P_N$. The energy is $2\sum \mathrm{Re}(H_{xy}P_{yx})$. The phase minimizing a given summand can be chosen independently on each edge. Both compact minima are attained. At an optimizing pair, $H_{xy}P_{yx}=-|P_{yx}|$ on every edge. For any field $A$ and any of its occupied projections $P_A$, it also follows that
$$
E(A)-E_*(L)\ \ge\
2\sum_{\langle xy\rangle}\bigl(|(P_A)_{yx}|+
                  \mathrm{Re}(H_{xy}(P_A)_{yx})\bigr)\ge0. \tag{2}
$$
Thus at a true minimizer each bond current vanishes individually. This remains true if the Fermi level is degenerate, for every choice of its occupied projection. If an optimizing $P$ has a zero entry on an edge, an arbitrary phase change on that edge keeps the globally minimal energy, by using the same $P$ in the variational principle. A subsequent [all-minimizer estimate](global-field-bound.md) proves that these edge entries are bounded away from zero on the square lattice. The constraint $P^2=P$ in (1) is nonlocal.

## Passing to the periodic bulk problem

Let $B$ be the infimum of infinite-volume energy per site at density $1/4$ over all periodic fields of arbitrary finite period; within a period, all phases and the distribution of occupied bands are free. Then
$$
\lim_{\substack{L\to\infty\\ L=2\bmod 4}} E_*(L)/L^2=B . \tag{3}
$$
One direction follows from the [twist-average bound](quarter-gap-bounds.md): $B\le\operatorname{sinc}(\pi/L)E_*(L)/V$ and $|E_*|/V\le1/\sqrt2$. For the other, fix any periodic field and choose a square period $p$ divisible by four (repeat its unit cell if needed). Let $M=p\lfloor L/p\rfloor$. Its $M\times M$ torus energy per site at exactly quarter filling tends to its bulk energy. Indeed the Bloch sums of $\mathrm{tr}(\mu-H(k))_+$ converge to the integrals uniformly in $\mu\in[-4,4]$, by continuity on a compact set. Maximizing $\mu/4$ minus this trace per site gives the canonical energy even if there is no gap. Embed the $M\times M$ square in the $L$ square, cutting the two wrap seams. Cutting costs $O(M)$ in the energy of any trial projection, since each deleted edge changes the trace by at most two. Extend the projection by $N-M^2/4$ vectors on the remaining sites; this costs at most four per vector and there are $O_p(L)$ of them. The projection is block diagonal, so the new joining bonds have zero trial expectation. Dividing by $V$ and taking the infimum over the chosen periodic field proves (3).

For the uniform field the corresponding limit $U_\infty$ is the filled first-band integral. Consequently the proposed exponential reverse inequality would prove **$B=U_\infty$ for every periodic competitor**. Conversely any strictly better periodic bulk field would refute that inequality by a gain of order $L^2$ even along $L=2\bmod4$. Knowledge that $B=U_\infty$ alone gives the explicit all-field bound $\Delta_L\le\pi^2/(6\sqrt2)$ via twist averaging. Improving this size-independent bound to $C r^m$ requires additional control. A quantitative result assuming a Fermi gap is in the [companion analysis](quarter-gap-bounds.md).

## Reverse inequality in a full-dimensional neighborhood

For a field $A$ define $\eta$ as the least maximum angular bond difference from any uniform field of either orientation, optimizing also over the two holonomies and site gauges. Distances are in radians. This permits arbitrary independent variations of the $2V$ bonds. Put
$$
p=(m-1)/2,\quad t=r^p/p,\quad
g=\sqrt{4+\sqrt8}-\sqrt{4-\sqrt8},\quad K=\tfrac12+8/g .
$$
**Theorem.** For every odd $m\ge3$ and $\eta\le g/16$,
$$
E(A)\ \ge\ E_U(L)-L^2[200t\eta+K\eta^2]. \tag{4}
$$
In particular in the full-dimensional tube $\eta\le Mt$, for fixed $M>0$ and all sufficiently large $m$, **every field** satisfies the reverse inequality with the explicit total-energy constant
$$
E(A)\ \ge\ E_U(L)-C(M)r^m,\qquad
 C(M)=\frac{36}{r}\bigl(200M+KM^2\bigr). \tag{5}
$$
A [fixed plaquette neighborhood theorem](fixed-neighborhood.md) now reduces the missing global step to qualitative confinement of unrestricted minimizers toward one uniform orientation.

To prove (4), first bound the individual bond currents of any uniform representative, at arbitrary twists. Write $J_x,J_y$ for derivatives of its total energy with respect to each positive horizontal or vertical bond phase. The $2\times2$ gauge in the [two-mode computation](quarter-gap-bounds.md) has period two; boundary twists can be distributed across the entire torus. Each current therefore depends only on the two parities. Gauge invariance gives zero discrete divergence at every site. In the parity basis this fixes their form:
$$
 J_x=c_x+b_x(-1)^y+h(-1)^{x+y},\qquad
 J_y=c_y+b_y(-1)^x-h(-1)^{x+y}.
$$
These five coefficients can be estimated separately without imposing periodicity on the later perturbation.

* The alternating contributions $b_x,b_y$ are the two one-direction derivatives of the energy per site in the original angles. By (2a) of the companion computation each has magnitude at most $84t$, including the factor $2$ from $d=\sin(2\epsilon)$.
* The constants $c_i$ are $L$ times the twist derivatives of the energy per site. The one-variable uniform band-energy coefficients satisfy $|c_k^f(C)|\le3r^{k-1}$ for $k\ge1$. Indeed the positive cut weight in the [original formula (6)](even-square-flux.md) permits factoring out $r^{k-1}$, leaving $|c_1^f|\le \sup |f|<3$. The term of winding number $j$ in the energy is $\bar c_{jm}^f\cos(2j\beta)/2$, and likewise for the other direction. Thus $|c_i|\le(6m/r)r^m/(1-r^m)^2<7t$. For the last inequality use $p(2p+1)r^p\le1$ for $p\ge1$, which follows from $r<0.11$ by induction.
* Test the horizontal checkerboard phase $\gamma(-1)^{x+y}$. In the two-site bipartite block its determinant becomes $2s_y-2i e^{2i\gamma}s_x$, where $s_x=\sin a$, $s_y=\sin b$ on the two Bloch grids. Differentiation of the four-site characteristic polynomial at zero gives $h$ as the grid average of $-s_xs_y/(z\sqrt w)$, with $w=12+2\cos(2a)+2\cos(2b)$ and $z=-\sqrt{4+\sqrt w}$. The integrand is antiperiodic in each variable under a shift by $\pi$. Throughout $|\operatorname{Im} a|,|\operatorname{Im} b|\le3/4$ its modulus is below one, since $\Re w\ge12-4\cosh(3/2)>2$, $|z|\ge2$, and $|\sin a|,|\sin b|\le\cosh(3/4)<1.3$. Fourier contour shifts and the two odd meshes retain only odd multiples of $m$ in *each* coordinate. Hence $|h|\le[2e^{-3m/4}/(1-e^{-3m/2})]^2\le5e^{-3m/2}\le t$. The last inequality follows from $r>1/10$, $10/e^3<1/2$ and $p/2^p\le1/2$.

Consequently every $|J_i|$ is at most $100t$ for either orientation. From a nearest uniform representative join $A$ by interpolating each principal angular increment linearly. The initial derivative of the energy per site has magnitude at most $200t\eta$. Along this path $\|H-H(0)\|\le4\eta$, $\|H'\|\le4\eta$, and $\|H''\|\le4\eta^2$. Weyl's inequality leaves an occupied-to-empty gap at least $g-8\eta\ge g/2$. The gapped second-derivative formula for the occupied energy now gives $|e''|\le(1+16/g)\eta^2$. Taylor's theorem proves (4). Multiplication by $L^2=4m^2$, using $m/p\le3$, proves (5).

There is also an unconditional displacement statement for **every** unrestricted minimizer $A_*$. The two alternating modes and the analytic bound $\kappa\le1/8$ give $\liminf\Delta_{2m}/r^m\ge\sqrt{96}(2\sqrt6/\pi-1)/(2\pi)>0.8$. Since $C(10^{-6})<0.08$, (5) implies
$$
\eta(A_*)>10^{-6}\,r^p/p. \tag{6}
$$
For a plaquette version let $\delta$ be the least maximum angular plaquette deviation from a common uniform sign. If $V\delta<2\pi$, the sum of the real, principal plaquette deviations is zero by the torus flux identity. Denote these deviations by $F(x,y)$ and their row means by $\bar F(y)$. The periodic bond angles
$$
a_y(x,y)=\sum_{j<x}(F(j,y)-\bar F(y)),\qquad
a_x(x,y)=-\sum_{k<y}\bar F(k)
$$
have curl $F$ and maxima at most $2L\delta$. The residual field is uniform and its holonomies are allowed in $\eta$. Hence $\eta\le2L\delta$ in this case. When $V\delta\ge2\pi$, the plaquette displacement is already polynomially large. Thus every unrestricted minimizer also has $\delta>10^{-6}r^p/(2Lp)$ eventually. These are lower bounds on displacement; upper bounds such as the explicit ones proved for the alternating family would require a global compactness or coercivity estimate.

## A check with all phases free

We compared the two-direction alternating ansatz with a full variation of $2L^2$ bonds. Each full-matrix run starts from the optimized ansatz and four reproducibly perturbed fields. The table is in **total** hopping-energy units. These are local-search results from double precision.

| Side $L$ | Gain after optimizing the two alternating modes and both twists | Largest gain found when all bonds varied |
|---:|---:|---:|
| 6 | 0.00834130 | 0.00965380 |
| 10 | 0.0000885424 | 0.0000889570 |
| 14 | 0.000000901853 | 0.000000902185 |

The finite matrices even retain nonzero derivatives in omitted directions at the two-mode stationary points (largest bond derivatives about $1.39\times10^{-3}$ and $1.58\times10^{-5}$ at the first two sizes). This provides a concrete reason to keep the family computation separate from an unrestricted proof. The three-amplitude, period-two stationary values independently reproduce the unrestricted runs at these sizes; they are tabulated in the [stationary-branch record](../verification/quarter-gap.txt). Double precision and finite starts cannot identify all minimizers or establish an exponential rate. [Program](../tools/check_unrestricted_flux.py) · [Numerical output](../verification/unrestricted-flux.txt)

