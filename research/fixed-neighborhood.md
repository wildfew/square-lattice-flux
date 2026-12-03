# Rigidity in a fixed plaquette neighborhood, with independent bond phases

The [finite-radius theorem](finite-radius.md) uses the result below as its final local step and enlarges the input angular radius to $1/50$.

Let $E_U(L)$, $E_*(L)$ and $E_2(L)$ be the optimal total quarter-filled energies on the even square torus in the uniform quarter-flux sector, among all fields, and among all fields with a two-periodic bond gauge and both holonomies free. For a field $A$ define
$$
d_\Phi(A)=\min_{\sigma=\pm1}\max_p
  |\arg \exp(i(\Phi_p(A)-\sigma\pi/2))|.
$$
Angles are in radians. The angular bond metric $\eta$ also minimizes over gauges, both holonomies and both orientations. Let $L=2m$ with odd $m$, $r=5-\sqrt{24}$, $p=(m-1)/2$ and $t_m=r^p/p$.

**Theorem.** Put
$$
K=406186863188823244800,\qquad \delta_0=1/(1000K)>2.46\,10^{-24}.
$$
For all sufficiently large odd $m$,
$$
\min_{d_\Phi(A)\le\delta_0} E(A)=E_2(L),\qquad
E(A)\ \ge\ E_U(L)-708526080\,r^m\quad(d_\Phi(A)\le\delta_0).
\tag{1}
$$
**Every** minimizer on the left has an exactly two-periodic bond gauge with free twists, and satisfies $\eta\le126976\,t_m$. The gain of this minimum is asymptotic to the positive constant in the [two-periodic theorem](global-cell.md) times $r^m$ (coefficient about $4.23$). The radius here is small but independent of $L$. The admissible field can vary independently on every bond and its principal flux sum need not agree with that of the uniform field.

Consequently every unrestricted global minimizer obeys a dichotomy: it is gauge-equivalent to a two-periodic minimizer with the stated exponential localization, or it has $d_\Phi>\delta_0$. The [global theorem](global-sos.md) now proves this convergence with an explicit exponential rate. Even a single unrestricted minimizer in this fixed neighborhood at each large size would prove the energy bound for all fields at those sizes, though distant co-minimizers would still need to be excluded for global rigidity.

## A common chemical potential and coercivity of the bulk energy

It suffices to treat positive background flux; complex conjugation gives the negative case. On the plane prescribe real deviations $F_p$ of an arbitrary finite period, $\delta=\|F\|_\infty\le1/6000$, and interpolate the **plaquette fluxes** $\pi/2+s F_p$ for $0\le s\le1$. A bond connection always exists on the plane; translations by a field period preserve its plaquettes and thus act up to site gauge. The diagonal of a gauge-invariant local function is consequently periodic. We use $\langle\cdot\rangle$ for its average per site. Intermediate points on this path can have irrational mean flux and need not define a connection on the finite torus. Only the endpoints will be compared on a torus.

The quartic $W=H^4-8H^2+4I$ has norm at most five along the path. Indeed around any site choose a comparison gauge on the radius-four square in which all excess horizontal angles vanish and vertical angles are signed partial row sums of the excess flux starting at its central column. They have magnitude at most $4\delta$. Each length-four path differs by at most $16\delta$ in its phase factor from its uniformly magnetized counterpart, and each length-two path by at most $8\delta$. Comparing a row of $W$ with the uniform row costs at most $(4^4\,16+8\cdot4^2\,8)\delta=5120\delta$ in absolute row sum. The uniform row sum is at most four by the Chambers identity. Hermiticity gives the operator bound; the same proof works on large finite tori. The gauge can be chosen separately at each site for this norm estimate.

Consequently $D=(H^2-4I)^2=12I+W$ lies in $[7,17]$. The interval $[-12/5,-13/10]$ is a common gap, since the negative high band lies below $-\sqrt{4+\sqrt7}$ and negative inner levels have magnitude at most $\sqrt{4-\sqrt7}$. For any $\mu$ in this interval the signed grand potential $\omega_\mu=\langle(H-\mu)1_{H<\mu}\rangle$ is the average of the diagonal of
$$
-\frac14\big(\sqrt{4+\sqrt D}+\mu\big)\,[I+(H^2-4I)/\sqrt D].
\tag{2}
$$
The omitted terms are bipartite odd and have zero site diagonal. In particular this formula does not choose how many bands are occupied at nearby mean flux. Expand it in terms $(a_n I+b_n(H^2-4I))W^n$. Both coefficients have absolute value at most $2\,10^{-n}$ by Cauchy's estimate on $|x|=10$ with $D=12+x$. Each term is a sum of closed walks of length at most $R_n=4n+2$.

At uniform field the first derivative of the bulk grand potential in the direction $F$ is $\langle F\rangle$ times the slope in the homogeneous flux direction, by translation invariance of each closed-walk coefficient. There is a chemical potential $\mu_0$ in this common gap for which the homogeneous slope vanishes. Here is an explicit sign test. At $\mu=-12/5$ the order-32 spectral polynomial gives slope $0.102515$ (rounded); at $\mu=-13/10$ it gives $-0.072556$. In the uniform Landau gauge the derivative of the upward factor $e^{ixB}$ is $ix e^{ixB}$. Thus the origin derivatives of all powers $H^j$ needed in the polynomial follow by a Gaussian-integer walk recurrence. The dyadic spectral-coefficient and Cauchy tail errors together are below $0.016$ at each endpoint. For the tail use the local estimate below with one derivative, the uniform bound $\|W\|\le4$ improved to $\|W(z)\|\le5$ on the Cauchy circle, and $M_x\le R_n$ for a unit homogeneous direction: the tail is bounded by $60\cdot8192\sum_{n\ge33}R_n2^{-n}$. Formula (2) depends affinely on $\mu$. The two strict signs give $\mu_0$ by interpolation. [Exact sign test](../tools/verify_flux_magnetization.py) · [Output](../verification/flux-magnetization.txt)

The [all-momentum stiffness certificate](bulk-stiffness.md) gives
$$
\omega_{\mu_0}''(0)[F,F]\ \ge\ \tfrac1{200}\langle F^2\rangle .
\tag{3}
$$
To include the homogeneous mode without conflating bond twists and magnetic flux changes, first consider each finite walk term of (2) on the plane. A closed walk has phase equal to the sum of the fluxes times its integer winding numbers around the enclosed plaquettes. Its second derivative in plaquette variables is a translation-invariant, finite-support quadratic form. Thus its Fourier multiplier is continuous at zero. The local Cauchy estimate below with two derivatives bounds the tail of the sum of the multipliers uniformly: for a real sine or cosine flux wave, $M_x\le R_n$ and the term is bounded by $120(8192R_n)^2 (3/5)^n$. For rational nonzero momenta with $k_x\ne0$ the flux wave comes from bounded periodic vertical bond variations. In the corresponding Bloch fibers the occupied rank stays fixed for sufficiently small variations. The $\mu$ term has zero second derivative and the canonical response is exactly the one computed in the certificate. By continuity this identity extends to both axes and zero; Parseval's identity gives (3) for any real periodic $F$.

For the Taylor remainder, write $g_{n,x}$ for the local diagonal term at site $x$ of order $n$. On its radius-$R_n$ square choose an axial link increment producing the flux direction $F$, based at the central column. Its largest magnitude $M_x$ there obeys
$$
 M_x\le R_n\delta,\qquad
 M_x^2\le R_n\sum_{p\in Q_{R_n}(x)} F_p^2 .
$$
Only plaquettes of this square enter; they may be counted repeatedly when averaging a field with a short period. Extend the increment by zero on the other bonds. For local derivatives at the parameter $s$ this gives exactly the same closed-walk phases on the square as the original global path, up to a site gauge. For complex shift $z$ with $|z|M_x\le1/8192$ the directed hopping and its reverse are continued with opposite exponential factors. The absolute row and column sums give $\|H(z)-H(0)\|\le8/8192$ and $\|H(z)\|\le5$ (here $H(0)$ denotes the real base at $s$). Telescoping the powers gives $\|W(z)-W(0)\|\le(4\cdot5^3+16\cdot5)8/8192<1$. Thus $\|W(z)\|\le6$, and $|g_{n,x}(z)|\le60(3/5)^n$. Cauchy's estimate yields $|g'''_{n,x}|\le360(8192M_x)^3(3/5)^n$. For $M_x=0$ the local derivative vanishes. Averaging the two displayed bounds on $M_x$ and using at most $(2R_n+1)^2\le9R_n^2$ plaquettes gives
$$
|\omega_{\mu_0}'''(s)[F,F,F]|\le K\delta\langle F^2\rangle,\quad
 K=3240\cdot8192^3\sum_{n\ge0}(4n+2)^4(3/5)^n .
$$
The exponential majorants justify termwise differentiation for each finite period; they do not depend on that period. Summing the elementary geometric moments gives the integer at the start of the theorem. Taylor's theorem, (3), and the vanishing linear term now give a bulk coercivity inequality:
$$
\omega_{\mu_0}(A)-\omega_{\mu_0}(U)\ \ge\
\tfrac1{500}\langle F^2\rangle\qquad(\delta\le\delta_0).
\tag{4}
$$

## Finite-volume suppression and winding sectors

Lift the finite field on the $L\times L$ torus periodically to the plane. Terms of (2) of walk length strictly below $L$ have identical average traces on the lift and torus for every twist. Each real term has norm bounded by $60(1/2)^n$ on either system. Hence the per-site discrepancy in $\omega_{\mu_0}$ is at most $240\,2^{-N_L}$ with $N_L=\lceil(L-2)/4\rceil$. The canonical energy always satisfies $E(A)/L^2\ge\mu_0/4+\omega_{\mu_0}^{\rm torus}(A)$, irrespective of the rank below $\mu_0$. The uniform bulk integral satisfies equality, and $E_U(L)/L^2\le U_\infty$ by uniform twisting and the common band gap. From (4), every $d_\Phi\le\delta_0$ field that is competitive ($E(A)\le E_U$) therefore satisfies
$$
 \langle F^2\rangle\le120000\,2^{-N_L},\qquad
 \max|F|\le\sqrt{120000}\,L\,2^{-N_L/2}.
\tag{5}
$$
The sum of the principal deviations is a multiple of $2\pi$. Its absolute value tends to zero by (5), hence it is exactly zero for large $L$. This is a consequence of the argument, not a restriction on the input sector. For zero sum, subtracting row means and integrating once in the two coordinate directions supplies a periodic link increment with $\eta\le2L\max|F|$. The leftover flat component is absorbed in the twists. The construction is explicit in the [all-bond paper](unrestricted-quarter.md). In particular $\eta\le1/(100000 L^2)$ for all sufficiently large $L$ on the competitive set. Its preliminary decay rate in (5) need not equal the final sharp rate.

There is a stronger finite consequence when the field changes the total flux. Put $k=(2\pi)^{-1}\sum_p F_p\in\mathbb Z$. The endpoint chemical potentials in the sign test give respective slopes greater than $1/20$ and less than $-1/20$. Use the first when $k>0$ and the second when $k<0$. Estimate (3) applies at either endpoint by the same continuity argument, and the third-derivative majorant is uniform in $\mu$. The linear term now has favorable sign. The canonical inequality gives
$$
 E(A)-E_U(L)\ \ge\ \frac{\pi}{10}|k|+
 \frac1{500}\sum_p F_p^2-240L^2\,2^{-N_L}\qquad(d_\Phi(A)\le\delta_0).
\tag{6}
$$
The orientation is measured relative to the nearer common uniform sign, after complex conjugation if necessary. Thus each additional or missing flux quantum costs at least $\pi/10-o(1)$ in total hopping energy at large size within this neighborhood. In particular spreading a single excess quantum over an arbitrarily large square cannot provide a violating sequence. The estimate includes redistribution of particles across the Fermi level.


**Uniform energy barrier.** On the boundary $d_\Phi=\delta_0$, at least one plaquette has $|F_p|=\delta_0$. Thus (6) gives $E(A)\ge E_U+\delta_0^2/1000$ for all sufficiently large odd $m$. Every continuous path in the space of bond phases from a two-periodic neighborhood minimizer to a field outside the neighborhood must cross this energy. In particular the minima obtained here are genuine local minima under all independent bond variations, with a positive total-energy escape cost independent of size. The numerical value of this proven barrier is very small. Its positivity does not exclude a lower state beyond it.

## Suppression of translations breaking the two-site period

Take a uniform two-periodic gauge with distributed twists. At any such representative let $h$ be a real bond variation of mean zero in each orientation and orthogonal to site gradients in the Euclidean bond norm. The infinite-plane Hessian on its periodic lift is bounded below by $\|\mathrm{curl}\,h\|_2^2/200$ in total-energy units. On the finite torus its difference from the uniform finite Hessian is $o(L^{-2})\|h\|_2^2$ uniformly in twists. Here are explicit majorants for this comparison. In the projector expansion used in the [stiffness proof](bulk-stiffness.md), terms with $4n+4<L$ give exactly equal trace Hessians because every marked closed walk lifts without winding. For larger $n$, allowing both bond directions gives $\|H'\|\le4\|h\|_\infty$, $\|H''\|\le4\|h\|_\infty^2$. The per-site absolute contribution of each term is bounded by $(300+30000n)(2/5)^n\|h\|_\infty^2$ by differentiating $W^n$. Twice the sum of these bounds times $L^2$ is $o(L^{-2})\|h\|_2^2$. At uniform finite twists the gapped rank equals $L^2/4$, as required for this canonical Hessian. Discrete Fourier decomposition gives
$$
\|\mathrm{curl}\,h\|_2^2\ge4\sin^2(\pi/L)\|h\|_2^2\ge16 L^{-2}\|h\|_2^2 .
$$

This lower bound persists, with a smaller coefficient, in an angular bond tube of radius $1/(100000 L^2)$. More precisely the difference between the total-energy Hessian at $A$ and that at the uniform representative is bounded by $3000\eta\|h\|_2^2$ for $\eta\le1/32$. Use the rectangle with real endpoints $-6,-2$ and imaginary endpoints $\pm1$ to select the occupied space. Its length is $12$. All uniform eigenvalues have distance at least $1/2$ from its boundary, and $\|H(A)-H(U)\|\le4\eta$ keeps the resolvents bounded by $4$. The difference of the resolvents is at most $64\eta$; the projector difference is at most $128\eta$. In the diamagnetic trace the second derivative has trace norm at most $2\|h\|_2^2$, and changing its bond phases costs at most $2\eta\|h\|_2^2$ in that norm. In the response trace $\oint\mathrm{Tr}(J R J R)\,dz/(2\pi i)$ the two $J$ factors have Hilbert–Schmidt norm $\sqrt2\|h\|_2$ and change by at most $\sqrt2\eta\|h\|_2$. Telescoping the four factors with the preceding resolvent bounds gives the quoted constant. Consequently the Hessian is strictly positive on the stated transverse mean-zero subspace throughout this tube for large $L$. It annihilates gradients, including all mixed terms with a gradient, by gauge invariance in additive link angles.

Write a competitive field from (5) as $U+a$ in additive angles with $\|a\|_\infty\le1/(100000L^2)$. Let $\bar a$ be its average over the translations by even steps in both directions. The path $U+\bar a+s(a-\bar a)$ stays in the same tube. At $s=0$ its derivative vanishes by the translation symmetry of the two-periodic gauge. The direction has mean zero in each orientation; its orthogonal gradient complement inherits the positive Hessian bound, and its gradient component drops out by gauge invariance. Integrating twice proves $E(U+a)\ge E(U+\bar a)$ with equality only when $a-\bar a$ is a site gradient. Every competitive field in the fixed plaquette neighborhood therefore has energy at least $E_2$. Fields outside the competitive set already have energy above $E_U$. Conversely the [global two-periodic minimizers](global-cell.md) have bond distance $O(t_m)$ and thus enter $d_\Phi\le\delta_0$ for large $m$. This proves (1) and the rigidity and dichotomy statements.

The radius, arithmetic signs and Hessian certificate serve different purposes. The small radius is a conservative explicit Taylor-remainder estimate. Neither a configuration outside it nor an isolated finite-size gain constitutes a counterexample to the proposed global bound. The proof gives no upper bound on $d_\Phi$ for unrestricted minimizers outside the fixed neighborhood.

