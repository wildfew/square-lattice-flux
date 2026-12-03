# Positive line tension of two straight chirality walls at quarter filling

Let $L$ be even and take a square torus of side $L$. Prescribe plaquette flux $+\pi/2$ on a stripe of $w$ successive columns and $-\pi/2$ on the remaining $L-w$ columns. The two noncontractible holonomies are free. The flux pattern is admissible since the total flux divided by $2\pi$ is $L(2w-L)/4$, an integer. Write $E_D$ for its quarter-filled canonical energy and $E_U$ for the best uniform-quarter-flux energy on the same torus.

**Theorem.** If $w\to\infty$ and $L-w\to\infty$, the canonical excess has the limit
$$
 \frac{E_D-E_U}{L}\ \longrightarrow\ 2\sigma_{\rm wall},\qquad 2\sigma_{\rm wall}>1/25.
 \tag{1}
$$
The limit is uniform in the wall holonomies. The exact eight-site formula (6) and its integer verification give $0.04843735<\sigma_{\rm wall}<0.04843767$ in hopping units for these prescribed sharp interfaces.

The observable is the equilibrium canonical energy. For the related all-period grand potential ratio $\gamma_4$, see the [comparison of normalizations](ratios.md).

## A residue-independent surface limit

Set $f_\mu(x)=\min(x-\mu,0)$ and $\Omega_\mu(H)=\operatorname{Tr}f_\mu(H)$. Compare any prescribed wall twists with any uniform reference twists and put
$$
 T_L(\mu)=L^{-1}[\Omega_\mu(H_D)-\Omega_\mu(H_U)].
$$
After a unitary conjugation the two matrices differ by rank at most $12L$. To see this, cut the two transverse joining seams and a longitudinal seam to obtain two open rectangles. This removes at most $3L$ bonds in each matrix, each of rank at most two. In the open negative-flux rectangle reflect one spatial coordinate so its flux becomes positive. Each simply connected rectangle now matches the uniform reference up to a site gauge, since its elementary plaquette holonomies coincide. The rank estimate follows by restoring the seams. In particular the two spectral counting functions differ by at most $12L$.

For a fixed polynomial $g$, $L^{-1}\operatorname{Tr}[g(H_D)-g(H_U)]$ is independent of $L,w$ and the twists once $L,w,L-w$ exceed twice its degree plus four. Indeed a diagonal element of $H^k$ counts phased closed walks of length $k$. Away from either interface the local field is exactly uniform of one sign; opposite orientations give the same real diagonal elements by complex conjugation. Near an interface, no such walk can wind around the torus or reach the other interface. Its contribution depends only on the local fluxes. There are two copies of the same straight interface, one with reversed orientation, each repeated $L$ times along its tangent. This proves stabilization of the polynomial trace per length.

For any absolutely continuous $f,g$ on $[-4,4]$, integration by parts against the counting functions gives
$$
 L^{-1}|\operatorname{Tr}[(f-g)(H_D)-(f-g)(H_U)]|
 \le12\int_{-4}^4|f'-g'|\,dx.
$$
Approximate the step derivative $f_\mu'$ in $L^1$ by a polynomial and integrate it. This proves existence of the same grand-potential limit $T(\mu)$ along every admissible sequence. The error bound is independent of twists. Moreover $|T_L(\mu)-T_L(\nu)|\le12|\mu-\nu|$, so convergence is uniform on $[-4,4]$ by compactness and a finite net. No spectral gap for the wall field was used.

Let $I$ denote the closed first gap of the infinite uniform system including its two band edges. The normalized canonical limit equals $\max_{\mu\in I}T(\mu)$. In fact with $N=L^2/4$ the finite canonical excess over the chosen uniform reference, divided by $L$, is
$$
 \max_{|\mu|\le4}
 \left[T_L(\mu)+L^{-1}(\Omega_\mu(H_U)+\mu N-E_N(H_U))\right].
$$
The parenthesis is nonpositive and vanishes on $I$ since precisely one uniform band is occupied (with the endpoint interpretation by continuity). Away from $I$ by a fixed positive distance, its value divided by $L^2$ converges uniformly to a strictly negative limit. This follows from the Bloch Riemann sums for the uniform field, uniformly in twists; the uniform integrated occupation grows on either adjacent band. Thus accumulation points of maximizing chemical potentials lie in $I$. Uniform convergence of $T_L$ proves the formula, with arbitrary twists in both matrices. In particular it suffices to lower-bound $T(-2)$.

## A four-site transfer identity

For the lower bound choose the convenient subsequence $L=8a$, $w=L/2=4a$, using zero twists. Fourier transform along the straight interfaces, with tangential angle $v=2\pi j/L$. The potential along the positive domain is $2\cos(v+\pi x/2)$ and along the reversed domain it is $2\cos(v-\pi x/2)$ relative to the beginning of that domain. The flux signs follow by taking consecutive differences. Use $T(d)=\left(\begin{smallmatrix}d&-1\\1&0\end{smallmatrix}\right)$, $d_j=z-2\cos(v+\pi j/2)$ and $T_j=T(d_j)$. The two four-site monodromies are
$$
 B=T_3T_2T_1T_0,\qquad C=T_1T_2T_3T_0,\qquad
 \operatorname{Tr}B=\operatorname{Tr}C=p=P(z)-2\cos(4v),\quad
 P(z)=z^4-8z^2+4 .
$$
Direct multiplication gives
$$
 B-C=d_2(d_1-d_3)\begin{pmatrix}1&0\\ d_0&-1\end{pmatrix},\qquad
 \operatorname{Tr}(CB)-\operatorname{Tr}(B^2)=-X,\quad
 X=16\sin^2(v)(z+2\cos v)^2.
$$
The trace identity follows by squaring the difference and using equal traces and determinants. The secular determinant of a nearest-neighbor cycle with end twist $\alpha$ is its monodromy trace minus $2\cos\alpha$: a wave function must return with eigenvalue $e^{i\alpha}$, and both sides are monic polynomials of the same degree (equivalently, expand the cyclic determinant).

For $z=-2+iy$ take the root $\lambda+\lambda^{-1}=p$ with $|\lambda|>1$. The bound $|P|\ge12$ gives $|p|\ge10$ and $|\lambda|\ge(10+\sqrt{96})/2$. By Cayley–Hamilton, $B^a$ and $C^a$ are affine functions of $B,C$ with common linear coefficient $(\lambda^a-\lambda^{-a})/(\lambda-\lambda^{-1})$. Writing the uniform monodromy as $B^{2a}$ and the wall monodromy as $C^a B^a$ gives the determinant ratio
$$
 R_a=1-U\frac{(\lambda^a-\lambda^{-a})^2}
                 {\lambda^{2a}+\lambda^{-2a}-2\cos\alpha},\qquad
 U=\frac{X}{p^2-4}.
 \tag{2}
$$
At $\alpha=0$, the fraction **is exactly one**, at every $a$, even before taking the large-width limit. Thus $R_a=1-U$ identically at the twists used here. This cancellation also avoids having to take logarithms through limiting zero eigenvalues.

For a pair of matrices of equal trace the grand-potential difference is $-1/\pi$ times the integral from zero to infinity of the log modulus of their determinant ratio at $z=\mu+iy$. Indeed $f_\mu(x)=(x-\mu-|x-\mu|)/2$ and $\int_0^\infty\log(1+w^2/y^2)\,dy=\pi|w|$ for real $w$. Applying $-\log x\ge(1-x^2)/2$ in each one-dimensional fiber, then passing to the transverse Riemann integral, gives
$$
 T(-2)\ \ge\ \frac1\pi\int_0^\infty\frac1\pi
  \int_0^\pi \left[\Re U-\tfrac12|U|^2\right]\,dv\,dy.
 \tag{3}
$$
Evenness in $v$ gives the inner normalization. The rational integrand is continuous down to $y=0$ since $|p|\ge10$, and the integrable tail estimate below is uniform in $v$, justifying convergence. Zeros of the wall determinant at the reference chemical potential do not obstruct this lower bound.

## Parallel walls and a closed rectangular domain

**Parallel interfaces.** Take an even number $J=J_L\ge2$ of straight parallel walls on the even square, with alternating flux signs between consecutive walls. If the smallest stripe width tends to infinity, then
$$
 \frac{E_D-E_U}{J L}\ \longrightarrow\ \sigma_{\rm wall} . \tag{4}
$$
Both $J$ and the relative widths may vary. The total torus plaquette product is one because the number of negative plaquettes is $L$ times an integer and $L$ is even. Cutting the $J$ interfaces and one transverse seam unwraps all rectangles. The simultaneous rank comparison is now at most $4(J+1)L$, hence the interlacing argument is uniform after division by $JL$. For a fixed polynomial each wall has exactly the same local trace per unit length as in (1) once stripe separation exceeds twice the degree. Thus the normalized grand excess converges to $T(\mu)/2$. The density residual in the canonical optimization is weighted by $L^2/(JL)=L/J$, which tends to infinity because it is at least the minimum stripe width. This gives (4) by the same gap argument.

**One closed domain.** On an even $L\times L$ torus let a nonwrapping axis-aligned $a\times b$ rectangle of plaquettes have negative quarter flux and all remaining plaquettes have positive quarter flux. Assume $ab$ is even (the total flux product is then one). Suppose for a fixed $\epsilon>0$ that
$$
 \min(a,b,L-a,L-b)\ge\epsilon L,\qquad \mathcal P=2(a+b).
$$
Then for any compatible holonomies,
$$
 (E_D-E_U)/\mathcal P\ \longrightarrow\ \sigma_{\rm wall}. \tag{5}
$$
For the rank comparison use the two vertical and two horizontal lattice cuts at the rectangle's edges, together with the periodic seams if those cuts do not already unwrap the coordinate directions. This removes at most $6L$ bonds from either matrix and partitions the sites into simply connected rectangular pieces. With cuts placed through the boundary plaquettes, each surviving square in a piece has just one flux sign. Reflect the negative piece and gauge on all pieces to match the cut uniform reference. The resulting rank cost at most $24L$ is $O_\epsilon(\mathcal P)$. For polynomials of degree $d$, sites within $d$ steps of a corner comprise $O_d(1)$ exceptions to the straight-wall local count. The remaining four sides have the same contribution per unit length by rotation, reflection and complex conjugation. With the size conditions all nonadjacent boundaries are eventually farther apart than $2d$. The polynomial trace difference divided by $\mathcal P$ tends to the single-wall limit. The rank estimate passes this to $f_\mu$, and $L^2/\mathcal P\to\infty$ passes it to canonical filling. This rules out one macroscopic closed island with sharp right-angle corners as a lower-energy competitor. Arbitrarily shaped microscopic networks or additional phase relaxation at the interfaces are outside these statements.

**Mesoscopic and polygonal islands.** The lower comparability condition in (5) can be removed: for one rectangle it suffices that $a,b,L-a,L-b$ all tend to infinity and $ab$ is even. More generally take a single connected plaquette island with a simple, nonwrapping, axis-aligned polygonal boundary, even plaquette area, and perimeter $\mathcal P\to\infty$, $\mathcal P=o(L^2)$. The following explicit sufficient conditions imply (5): the number of sides is bounded, each side length tends to infinity, the minimum distance of nonadjacent sides tends to infinity, and the island lies in a coordinate box with both gaps to its nearest translated copies tending to infinity. The exterior contains a horizontal and a vertical torus generator outside that box. Nearest-distance conditions use the periodic geometry. These hypotheses control close parallel strands and corners; they need not hold for a general interface.

For the sharper rank bound, isolate the vertices of the polygonal boundary in both fields. Removing their incident bonds cuts at most $4\mathcal P$ edges per matrix. Interior cycles have exactly the holonomies of the complex conjugate of the positive reference after a gauge change, because all enclosed plaquettes are negative and the island is a disk. The interior block and its complex conjugate have identical real spectra, hence are unitarily equivalent as finite Hermitian matrices, even for a geometrically asymmetric polygon.

In the exterior, compare the wall field with a uniform reference whose two twists match the two exterior torus generators. Every exterior cycle with zero total torus homology has trivial relative phase. To verify this, fill the cycle by an integer plaquette two-chain. Its coefficients on adjacent negative plaquettes agree because the exterior walk crosses no common edge in the island. They therefore have one common integer value throughout the connected island. Its only relative flux contribution is a multiple of $\pi$ times the even island area, hence trivial. Combining any exterior cycle with the two matched generators reduces to this case. Site gauges thus identify the exterior blocks; the isolated vertices carry zero diagonal. By restoring the incident bonds, the rank estimate for the matched reference is at most $16\mathcal P$, independent of $L/\mathcal P$.

For a polynomial of degree $d$, all but $O_d(1)$ of the interfacial sites in the trace comparison lie along locally straight sides; the implicit bound can include the fixed maximum number of corners. The resulting normalized limit per perimeter is the one already computed for a single wall. Interlacing transfers it to the grand-potential trace with the matched reference. Canonical optimization again selects the uniform gap because $\mathcal P=o(L^2)$. Finally the total **canonical** energy of the matched uniform reference differs from the best uniform reference by $O(1)$, negligible compared with $\mathcal P$. One elementary bound is $\pi^2/2$: distribute each of the two twist differences, chosen in $[-\pi,\pi]$, equally over the $L$ parallel steps, and use the occupied projection at the optimal uniform twists as trial. Both linear twist derivatives vanish there by the occupied gap and twist optimality. The remaining matrix difference has row norm at most $2\pi^2/L^2$, giving the stated constant at rank $L^2/4$. This last argument compares canonical energies, so it imposes no uniform boundary estimate for metallic chemical potentials outside the gap.

## Stability under changes of interface bonds and plaquette exchanges

Write $\mathcal P$ for the sharp reference's total interface length in (4) or (5), including the two-wall case $\mathcal P=2L$. For any modified field $A$ let $b(A,D)$ be the infimum of the sum of absolute changes of the **complex bond hoppings**, counting each undirected edge once, over reference fields with the sharp plaquette pattern $D$. Site gauges and both reference twists are free. For arbitrary changes anywhere on the lattice,
$$
 E(A)-E_U\ \ge\ \min_{\Phi(H)=D} E(H)-E_U-b(A,D).
 \tag{8}
$$
Indeed changing one bond by a complex number $z$ adds a Hermitian matrix with nonzero eigenvalues $\pm |z|$. Its trace against any occupied projection lies in $[-|z|,|z|]$. The variational principle and summation over bonds give (8). The uniformity in the preceding interface limits therefore gives the lower bound $\sigma_{\rm wall}-\limsup b(A,D)/\mathcal P$ for the limiting inferior of the excess per unit sharp perimeter. This estimate permits arbitrarily large phase changes on individual bonds and aperiodic changes along an interface. It is positive whenever the cost per unit length stays strictly below $0.04843735$.

This criterion can be applied using plaquettes alone. Moving a signed angle $\theta$ from one plaquette to a neighbor changes only the intervening bond and costs $2|\sin(\theta/2)|$. Any sequence of such moves from $D$ to the prescribed plaquettes bounds $b(A,D)$ by the sum of their costs, since fields with those final plaquettes differ only by gauge and holonomies, and the flat difference can be incorporated in the sharp reference. In particular, exchange any pair of neighboring opposite-sign quarter-flux plaquettes by one shift of $\pi$. After $s_L$ adjacent exchanges, including overlapping exchanges or ones away from the boundary, the canonical energy satisfies
$$
 E(A)-E_U\ \ge\ \sigma_{\rm wall}\mathcal P-2s_L+o(\mathcal P).
 \tag{9}
$$
Thus $\limsup s_L/\mathcal P<0.024218675$ suffices for a strictly positive asymptotic excess per unit length. These moves can reverse individual plaquettes completely and change the shape and connectivity of the original domain. The criterion does not bound the cost of optimizing every bond in a wide transition layer.

## An exact eight-site formula

At $\alpha=0$ the ratio (2) is independent of $a$ as a meromorphic function of $z$. Hence the signed spectral counting measure of each one-dimensional wall fiber relative to the uniform fiber is already the measure for $a=1$. This follows from the zeros and poles of the rational characteristic-polynomial ratio including multiplicities, or from its logarithmic derivative. Let $H_D^8(v)$ be the periodic eight-site hopping chain with diagonal $2\cos(v+\pi k/2)$ for $k=(0,1,2,3,0,-1,-2,-3)$; $H_U^8$ has $k=(0,1,\ldots,7)$. The limiting canonical tension has the exact variational formula
$$
 2\sigma_{\rm wall}=\max_{\mu\in I}\frac{1}{2\pi}\int_0^{2\pi}
 \operatorname{Tr}\bigl[f_\mu(H_D^8(v))-f_\mu(H_U^8(v))\bigr]\,dv. \tag{6}
$$
All operators in this integral have fixed size. A floating-point evaluation using 65,536 angular samples gives $\mu\simeq-1.8973644$ and $\sigma_{\rm wall}\simeq0.04843751$. [Numerical program](../tools/check_wall_tension.py) · [Mesh comparison](../verification/wall-tension.txt)

A second, independent [integer program](../tools/verify_wall_tension.py) encloses the canonical line tension in (6) itself:
$$
 0.04843735 < \frac{1336122677568185}{27584547717644288}
 \ \le\ \sigma_{\rm wall}\ \le\
 \frac{1336130801353401}{27584547717644288}<0.04843767 .
\tag{7}
$$
**Quadrature through level crossings.** The earlier [Lipschitz enclosure](../verification/wall-tension-exact.txt) gave $0.0468<\sigma_{\rm wall}<0.0501$ using a bound $16\pi/M$ for the error in the two-wall cost. A second-order bound follows from the variational principle even if eigenvalues cross the chemical potential. For either eight-site matrix put
$$
 F(v)=\operatorname{Tr}f_\mu(H(v))
 =\inf_{0\le Q\le I}\operatorname{Tr} Q(H(v)-\mu I).
$$
Every function in the infimum has second derivative at most $K=16$, since $\|H''(v)\|\le2$ and $\operatorname{Tr}Q\le8$. Thus $F(v)-Kv^2/2$ is concave on the real line, being an infimum of concave functions. Write $h=2\pi/M$ for the spacing and $S_M$ for the equal-weight mean on the periodic grid. Then
$$
 -Kh^2/12\ \le\ \frac1{2\pi}\int_0^{2\pi} F(v)\,dv-S_M F\ \le\ Kh^2/24.
$$
For the first inequality compare the concave function with the chord on each grid interval. The quadratic correction has mean $-Kh^2/12$ relative to the chord. For the second apply Jensen's inequality on intervals centered at the nodes, where the mean quadratic correction is $Kh^2/24$. Periodicity gives the same node sum in both estimates. Subtraction for the two traces costs at most $Kh^2/8=2h^2$, uniformly in $\mu$. Maximizing over the closed gap preserves this bound. This argument uses no regularity of individual eigenvalue branches.

For the discrete canonical calculation, reflection across sites 0 and 4 splits the wall matrix into an even path of length five with diagonal $(a,b,c,d,a)$ and squared off-diagonal hoppings $(2,1,1,2)$, and an odd path of length three with diagonal $(b,c,d)$ and unit hoppings. Here $a,b,c,d$ are the four successive real on-site cosines multiplied by two, not transfer-polynomial arguments. The code rounds each diagonal using interval-enclosed trigonometric values to a rational on the grid $D^{-1}\mathbb Z$, $D=2^{36}$, with error at most $D^{-1}$. Bisection using the signs of the leading path minors (symmetric tridiagonal inertia) locates every rounded eigenvalue within $1/(2D)$. Evaluating at odd half-grid indices makes the integer minors odd, so none vanishes. Sorting the wall levels across the entire grid bounds their lowest $2M$ sum and certifies that the discrete Fermi interval meets the uniform gap. For the two occupied uniform levels the explicit nested square root is bracketed with integer square roots to error at most $3/D$ per level. The energy difference per angular sample thus has arithmetic error at most $9/D$, in addition to the quadrature error above. Dividing by two for one interface gives (7). With $M=16384$ the one-wall error is at most $9/(2D)+(44/(7M))^2$. [Exact canonical output](../verification/wall-refined.txt)

## Rational verification

The [interval checker](../tools/verify_straight_walls.py) uses 128 angular intervals on $[0,\pi]$ and frequency steps $1/64$ on $[0,8]$. Outward-rounded cosine endpoints use the [rational trigonometric routine](../tools/verify_ninth_flux.py). Each angular interval is monotone for both $\cos v$ and $\cos(4v)$. The analytic formula for $P(-2+iy)$ and the complex rectangular operations of the [impurity checker](../tools/verify_bond_impurity.py) then give the lower bound for the integral in (3) **before** its exterior factor $1/\pi$:
$$
 \frac{79214343910921986719770}{604462909807314587353088}>\frac{13}{100}
 \qquad(0\le y\le8).
$$
For $y\ge8$ one has $|P|\ge y^4$ from its modulus expansion. Hence $|p^2-4|\ge y^8-4y^4$, while $|X|\le16(y+4)^2\le36y^2$. This gives $|U|\le37/y^6$. The magnitude of the remaining integral that could lower (3) is at most $\int_8^\infty 38y^{-6}dy<1/1000$. Since $\pi<22/7$, (3) implies $T(-2)>1/25$. This proves (1). [Exact certificate output](../verification/straight-walls.txt)

