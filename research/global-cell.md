# Global optimization over all two-periodic bond fields at quarter filling

Let $\mathcal C_2$ contain all square-lattice fields whose **bonds** have a $2\times2$-periodic gauge, together with free torus holonomies. All eight unit bond phases of a cell are free. The product of its four plaquette holonomies is one. A pattern of plaquette phases repeated every two sites with a different cell product can require a larger magnetic cell. The finite squares below have side $L=2m$ with $m$ odd. Denote the minimum total energy in $\mathcal C_2$ by $E_{2}(L)$, and the optimal uniform total energy by $E_U(L)$. Set $r=5-\sqrt{24}$, $p=(m-1)/2$, and $t_m=r^p/p$.

**Theorem.** At infinite volume within $\mathcal C_2$, uniform plaquette flux $+\pi/2$ or $-\pi/2$ gives the unique minimizing plaquette patterns at quarter filling. More strongly, these are precisely the maximizing patterns for $\mathrm{Tr}(H-9/5)_+$ per unit area. For all sufficiently large odd $m$, every minimizer of $E_2(L)$ is in the small-amplitude region of the full three-direction calculation. In the gauge-invariant maximum angular **bond** distance $\operatorname{dist}_U$ to uniform fields with all holonomies,
$$
\operatorname{dist}_U(A_*)\le 126{,}976\,t_m,\qquad
0\le E_U(L)-E_2(L)\le708{,}526{,}080\,r^m .
\tag{1}
$$
In particular the energy bound holds for **every amplitude and every field in $\mathcal C_2$**. Its sharp leading constant is
$$
\lim_{m\to\infty,\ m\ {\rm odd}}\frac{E_U(2m)-E_2(2m)}{r^m}
=\frac{\sqrt{96}}{2\pi}\left(\frac{2\sqrt6/\pi}{8\kappa}-1\right)\simeq4.23 ,
\tag{2}
$$
where $\kappa$ is the integrated one-direction stiffness. The onset size in (1) is not explicit. The proof combines a compact semialgebraic and trigonometric certificate with a band inequality valid on continuous parameter regions. [Original question](https://web.math.princeton.edu/~aizenman/OpenProblems_MathPhys/9802.OptFlux.html) · [Local estimates and definition of $\kappa$](quarter-gap-bounds.md)

## Global coordinates and correct occupations

Divide by the $+\pi/2$ background of the [four-site block construction](quarter-gap-bounds.md). Real lifts of the eight residual angles always exist. Write the four horizontal ones as $h_y+(-1)^x l_y$ and their vertical counterparts as $v_x+(-1)^y n_x$. The means of $h_y,v_x$ distribute the two twists. Their differences supply $\epsilon_x(-1)^y,\epsilon_y(-1)^x$. Site gauges span the three-dimensional kernel of $l_0-l_1-n_0+n_1$ on the four remaining real coordinates, since the real cell coboundary has rank three and this functional kills it. The remaining coordinate can be written as a horizontal checkerboard phase $\theta(-1)^{x+y}$. This linear reduction applies globally to every lift. Different choices of lifts, gauge, or torus twists can give different representatives.

Put $d=\sin(2\epsilon_x)$, $e=\sin(2\epsilon_y)$, $h=\sin(2\theta)$ and $x=\sin a$, $y=\sin b$ for Bloch angles $a,b$. Write $v=(x-d,y-e)$, $G_h=\left(\begin{smallmatrix}1&h\\h&1\end{smallmatrix}\right)$, and
$$
T=4-2(xd+ye),\quad J=4v^\top G_hv,\quad
\ell_1=\sqrt{T+\sqrt{T^2-J}},\quad
\ell_2=\sqrt{T-\sqrt{T^2-J}} .
$$
The eigenvalues are $\pm\ell_1,\pm\ell_2$. Indeed the $2\times2$ off-diagonal block has squared Frobenius norm $2T$ and squared determinant $J$. Uniform-angle averages are invariant under exchanges of $x,y$ and independent sign flips with the corresponding flip of $d$ or $e$ and $h$. Thus the full bulk domain reduces to $0\le d\le e\le1$, $-1\le h\le1$. Principal angles may be used for the integration and interpolation because the block spectrum depends only on these three sines and the two Bloch angles.

Let $\mu=9/5$ and for a fiber write
$$
g_\mu=\mu+\mathrm{Tr}(H-\mu)_+
=\max\{\mu,\ell_1,\ell_1+\ell_2-\mu\},\qquad
\ell_1+\ell_2=\sqrt{2T+2\sqrt J}.
$$
Here $\mathrm{Tr}$ is per four-site cell and $\langle\cdot\rangle$ denotes normalized Bloch integration. The sum of the largest one-quarter of eigenvalues per cell, allowing redistribution of occupied levels between all fibers, is at most $\langle g_\mu\rangle$ by the variational principle. The physical occupied energy has the opposite sign by bipartite symmetry. Uniform flux attains equality since $\mu$ lies in its first gap. Keeping both bands in this bound is essential, for example at $d=e=h=1$ bands overlap strongly.

## The region with one state per fiber

Call a parameter triple separated when
$$
P_\mu(x,y)=\mu^4-2T\mu^2+J\le0\qquad(x,y\in[-1,1]).
$$
Then $\ell_2\le\mu\le\ell_1$ and $g_\mu=\ell_1$ everywhere, including ties. The test reduces to four corners $(x,y)=(\pm1,\pm1)$ by convexity of $P_\mu$ in $(x,y)$. For fixed $h$ it is also convex in $(d,e)$, and for fixed $(d,e)$ it is affine in $h$. Testing the eight parameter-box vertices at the four momentum corners suffices for an entire box in $(d,e,h)$; monotonicity of the principal sines transfers this certification to boxes in the phase angles.

For any fixed $h,x,y$ the function $\ell_1$ is concave in $(d,e)$ on the entire square. The Lorentz-cone function $(T,w)\mapsto\sqrt{T^2-|w|^2}$ is concave there, and $(T,2G_h^{1/2}v)$ is an affine map into that cone, including $|h|=1$. Membership follows from the two squared singular values of the physical block. Composing with the increasing concave square root gives the assertion. Simultaneously changing $(x,y)$ to $(-x,-y)$ in the integral and applying Jensen therefore gives $\langle\ell_1(d,e,h)\rangle\le\langle\ell_1(0,0,h)\rangle$. At $d=e=0$, $T$ is constant and $J$ is affine in $h$, so $\ell_1(0,0,h)$ is concave in $h$. Changing the sign of one sine sends $h$ to $-h$, giving
$$
\langle\ell_1(d,e,h)\rangle\le\langle\ell_1(0,0,0)\rangle .
$$
The second step is strict for $h\ne0$, by strict concavity whenever $xy\ne0$ on an open set away from degeneracies. For $h=0$ and $(d,e)\ne0$ the first step is strict at $x=y=0$, since $T=4$ while $J=4(d^2+e^2)>0$, and remains strict on a neighborhood by continuity. Thus the only maximizing sine triple among separated parameters is $(0,0,0)$. Its angle lifts have $2\epsilon_x,2\epsilon_y,2\theta$ all in $\pi\mathbb Z$. The four fluxes $\pi/2+2\epsilon_x(-1)^y-2\epsilon_y(-1)^x+2\theta(-1)^{x+y}$ are then equal modulo $2\pi$ to one of $\pm\pi/2$.

## Certified exclusion of the remaining continuum of fields

Use $M=64$ equally spaced nodes on each momentum circle and $N=24$ parameter intervals per $\pi/4$ in the principal angles $\epsilon_x,\epsilon_y,\theta$. For any box not certified separated, the rigorous upper bound for its integrated $g_\mu$ is
$$
\max_{\rm vertices}\frac1{M^2}\sum_{a,b}g_\mu(a,b)
+\frac{\pi^2}{M^2}+\frac{3\pi^2}{32N^2}.
\tag{3}
$$
To prove this error bound, re-gauge the Bloch matrix so horizontal bonds have equal momentum phase $a/2$ and vertical bonds $b/2$. A second derivative in either momentum coordinate has spectral norm at most $1/2$, by the row-sum bound; in any one of the three phase coordinates that bound is $2$. These bounds apply to the Hamiltonian, even when a band crosses $\mu$. Linear interpolation of a matrix-valued function on an interval of length $s$ has norm error at most $s^2\sup\|H''\|/8$ by the integral remainder. Applying interpolation sequentially in five coordinates adds the bounds, since each interpolation is a convex combination of endpoints. On bipartite Hermitian $4\times4$ matrices the convex function $\mathrm{Tr}(H-\mu)_+$ is $2$-Lipschitz in operator norm because its maximizing projection has rank at most two. The interpolated matrix remains bipartite. Applying convexity at the vertices, then integrating the momentum weights, yields (3). Although the equally distributed gauge is periodic up to a unitary across a momentum seam, the trace is periodic, and integrates to the equally weighted node sum.

A uniform reference **lower** bound is also needed. In a momentum square centered at a mesh point, the average of the uniformly distributed-gauge hopping matrix is $\mathrm{sinc}(\pi/(2M))$ times its central value. Use the central top eigenvector throughout this square. Thus the continuum mean top band is at least the sample mean top band times $1-\pi^2/(24M^2)$.

The [integer certificate](../tools/verify_global_cell.py) gives the following bounds on the *continuous* problem, in units of reward per four-site cell:

| Quantity | Verified bound |
|---|---:|
| Ordered parameter boxes tested | 14,400 |
| Boxes certified separated | 1,601 |
| Other boxes, all occupations retained | 12,799 |
| Upper bound on $\langle g_\mu\rangle$ in these other boxes | $13743058039297/5050881540096 < 2.720923$ |
| Lower bound on the uniform top-band mean | $28229392836176335/10344205394116608 > 2.729005$ |

The strict margin exceeds $0.008082$ per cell for the 12,799 boxes. It is not a uniform margin over all nonuniform fields, as fields can approach the uniform family in the separated boxes.

For details on arithmetic, the grid sines are enclosed by the rational intervals in the [one-ninth verifier](../tools/verify_ninth_flux.py). A stored integer divided by $S=2^{23}$ approximates each sine with error at most $1/S$. The scaled $T$ uses one downward integer division; its absolute error is at most $9/S$. For $J$, the two squared differences give a total error at most $16/S$ before multiplying by four. The product of the differences has error at most $9/S$ after division; multiplying by $2h$ gives error at most $26/S$, including the uncertainty in $h$. The final integer division leaves $|J-J_{\rm stored}|\le170/S$. For the uniform lower bound, $16-4(x^2+y^2)$ can be rounded down by $20/S$ from the stored inputs. Upper and lower quadratic radicals are checked by squaring integers on either side of each proposed square root. NumPy floating-point square roots supply the proposals only. The scale keeps radicands below $200S^2<2^{54}$ and signed 64-bit intermediates and weighted sums within range. The interpolation errors use $\pi<22/7$. The [output](../verification/global-cell.txt) gives both exact fractions. Reproduce from the repository root with Python and NumPy:

~~~sh
python -B tools/verify_global_cell.py
~~~

Lean 4.36.0 separately verifies the sum-of-squares decomposition of the metric in $J$, its nonnegativity, the quadratic interpolation difference used in the vertex reduction, and the final exact rational margin by cross multiplication. The continuum interpolation argument and enumeration are supplied above and by the Python certificate. [Lean source](../lean/GlobalCell.lean) · [Command and axiom report](../verification/GlobalCell-lean.txt)

## From the bulk comparison to all finite two-periodic minimizers

For fixed twists, the mean of $g_\mu$ on the finite $m\times m$ mesh converges uniformly in twists and all three angles to its continuum integral. This follows from uniform continuity on the compact parameter and momentum domain, including at band crossings. On every closed set disjoint from the uniform sine triple, the continuum supremum is strictly smaller than the uniform reward by compactness and the preceding two arguments. Every finite-cell minimizer must therefore have $(d,e,h)\to0$, uniformly over the set of minimizers. Otherwise its reward would eventually be strictly below the available finite uniform reward on a subsequence. Angle lifts near multiples of $\pi/2$ differ from a uniform representative of one of the two signs by small angles, since the discrete multiples give precisely uniform plaquette flux. A flat gauge and the two twists absorb the remaining holonomies; complex conjugation handles the negative orientation. This puts every global minimizer in the previously analyzed fixed strong-convexity neighborhood.

The local calculation there gives $\|(d,e,h)\|_2\le62\cdot1024\,t_m$ and total gain at most $180\cdot62^2\cdot1024\,r^m$. The angular distance to the nearest lift in each coordinate is at most $(\pi/4)$ times its sine magnitude; the horizontal bond combines at most two such angles. In particular the maximum bond displacement is at most $2\|(d,e,h)\|_2$. This proves (1). The same local minimization gives (2). Since the minimizing cell field is stationary in every individual bond direction, this result also selects the cell minimum among the unrestricted stationary branches previously constructed. It leaves open whether an unrestricted global minimizer has a two-periodic gauge.

## A reverse inequality with a translation-breaking remainder for arbitrary bonds

For *any* field $A$ define the unnormalized gauge-invariant squared distance to the full cell class,
$$
Q_2(A)=\min_{\chi,C\in\mathcal C_2}
     \sum_{\langle xy\rangle}\left|e^{i(\chi_x-\chi_y)}H_{xy}(A)-H_{xy}(C)\right|^2,
$$
where $\chi$ ranges over all site phases and the displayed sum counts each undirected bond once. Equivalently choose a site gauge and eight independent period-two bond phases, with any twists distributed equally. Compactness gives a minimizing pair. For all sufficiently large odd $m$, without a smallness condition on $A$,
$$
\boxed{\quad E(A)\ge E_U(L)-708{,}526{,}080\,r^m-125\,Q_2(A).\quad} \tag{5}
$$
It would now suffice for the energy part of the unrestricted conjecture to prove $Q_2(A_*)=O(r^m)$ along some choice of actual global minimizers. Claim (5) does not supply this reverse control, or a supremum-norm upper bound for all actual minimizers. With $Q_2=O(r^m)$ allowed, a small number of bonds can individually depart from their closest template by much more than the $r^p/p$ tube radius.

To obtain a uniform dichotomy for the nearest template $C$, run (3) with the same grand chemical potential $\mu=9/5$ and require separation at **both** $17/10$ and $19/10$ in the vertex tests. In 1,050 boxes this puts $\ell_2\le1.7<1.9\le\ell_1$ for all momenta, yielding an occupied-to-empty gap $g_C\ge1/5$ even at arbitrary finite twists. In the other 13,350 boxes, the [certificate](../verification/global-cell.txt) proves that the continuum grand reward is at most $1719742893539/631360192512$, more than $0.005135$ below the uniform reward per cell. At finite size the difference between the grid average of $g_\mu$ and its continuum integral is at most $4\pi/m$, uniformly in everything: each momentum derivative of $H$ has norm at most one and the grand trace is $2$-Lipschitz. Compare each grid point with its centered square of radius $\pi/m$ in each coordinate. Thus for $m\ge12{,}000$ these latter boxes have $E(C)\ge E_U(L)+V/1000$, since the optimal uniform reward is at least its continuum mean.

In the chosen gauge let $W=H(A)-H(C)$ and $Q=Q_2(A)$. Then $\|W\|_{\mathrm{HS}}^2=2Q$. At a nearest template the phase on each parity-and-orientation orbit is parallel to the average of the unit bond phases on that orbit whenever their average is nonzero. If that average vanishes, any template phase on the orbit minimizes the chord sum. In both cases the average hopping is $\rho$ times the template hopping with $0\le\rho\le1$, and the orbit mean of the squared chord equals $2(1-\rho)$.

For a gapped template let $P$ be its occupied projector and $P'$ an occupied rank-$N$ projector of $H(A)$. Cell translations leave $P$ invariant and every off-diagonal $|P_{xy}|\le1/2$ because $\|P-I/2\|\le1/2$. Summing the orbit means gives $|\mathrm{Tr}(PW)|\le Q/2$. Further,
$$
 \mathrm{Tr}(H(C)(P'-P))\ge
 \frac{g_C}{2}\|P'-P\|_{\mathrm{HS}}^2.
$$
Indeed the occupation moved out of the filled space equals $\mathrm{Tr}((I-P)P')=\|P'-P\|_{\mathrm{HS}}^2/2$. Adding $\mathrm{Tr}((P'-P)W)$ and completing the square yields the lower bound $-\|W\|_{\mathrm{HS}}^2/(2g_C)$. Consequently $E(A)\ge E(C)-(1/2+1/g_C)Q\ge E_2(L)-(11/2)Q$. This argument permits arbitrary isolated defects of unrestricted strength; it needs a gap only at the certified template.

For any of the other boxes, the rank-$N$ variational principle alone gives $E(A)\ge E(C)-\sqrt{N}\|W\|_{\mathrm{HS}}\ge E_U(L)+V/1000-\sqrt{VQ/2}$. Completing the scalar square gives $V/1000-\sqrt{VQ/2}\ge-125Q$. These two cases and (1) prove (5).

## Phase-separated competitors with arbitrary particle redistribution

The common value $\mu=9/5$ makes a bulk exclusion possible even when macroscopic domains have different particle densities. Let a finite region of the plane be partitioned into domains, each a union of complete aligned four-site cells, with internal bonds in each domain given by the restriction of any member of $\mathcal C_2$ up to gauge. Let $B_{\rm cut}$ count the bonds that must be removed to obtain a direct sum of such restrictions, including any planarizing seams if the original sample is a torus. Inter-domain phases are unrestricted. Writing $U_\infty$ for the uniform quarter-flux energy per site, $V$ for the total number of sites and $\rho V$ for any integer occupation, one has on the bipartite system
$$
E(\rho)\ \ge\ V\big[U_\infty-\tfrac95(\rho-\tfrac14)\big]-B_{\rm cut}. \tag{4}
$$
For a domain projection $P_\Omega$, the variational principle gives $\mathrm{Tr}(P_\Omega(H-\mu)P_\Omega)_+\le\mathrm{Tr}\,P_\Omega(H-\mu)_+P_\Omega$, using the infinite periodic extension on the right. Each complete cell has the same diagonal trace, bounded by the uniform grand potential proved above. Restoring a single hopping can increase the positive trace by at most one, since its two nonzero eigenvalues are $+1,-1$. Finally, the sum of the largest $\rho V$ eigenvalues is at most $\mu\rho V+\mathrm{Tr}(H-\mu)_+$; bipartition changes its sign into the occupied bottom energy. This proves (4) and, at $\rho=1/4$ with $B_{\rm cut}/V\to0$, excludes a strict bulk energy-density improvement from this form of macroscopic phase separation. Equation (4) leaves room for interface-scale finite-volume gains.

## Common chemical potential with all constant fluxes

The last run of the [cell certificate](../verification/global-cell.txt) covers the whole interval $1.7558798\le a\le1.7558800$ for the **positive** spectral threshold. Separation is tested at both endpoints. For a fixed matrix the condition $\ell_2\le a\le\ell_1$ then holds between them as well. In all remaining boxes use
$$
 \max\{1.7558800,\ \ell_1,\ \ell_1+\ell_2-1.7558798\}
$$
for an upper bound at the interpolation nodes. The check separates 1,603 boxes and bounds the other 12,797 by $6874673808509/2525440770048<2.722168$ per cell. The same uniform lower bound exceeds $2.729005$. The concavity proof on the separated boxes is independent of the choice of threshold. Thus the strict uniform maximizers of the grand reward are unchanged throughout the interval.

In the convention of the bottom occupied band, take $\mu_0=-a$ from the [common supporting line](uniform-mixtures.md). The bulk grand energy of every member of $\mathcal C_2$ is at least $\omega_{\mu_0}(\pi/2)$, with equality only at either uniform quarter flux. The bound on domain mixtures in (4) consequently holds with slope $\mu_0$ even when some domains have arbitrary constant flux, with any allocation of the fixed total particle count. This joint comparison also allows a [local test for potential counterexamples](slow-fields.md).

