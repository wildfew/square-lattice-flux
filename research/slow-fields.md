# The reverse bound for arbitrarily large excursions with small adjacent flux changes

Let $L=2m$ with odd $m$, $r=5-\sqrt{24}$ and $V=L^2$. Energies are total at $N=V/4$. Optimize both holonomies in the uniform quarter-flux family to define $E_U$. Write $\operatorname{ang}(x)=|\arg e^{ix}|$. For plaquette neighbors define
$$
 J(A)=\max_{p\sim q}\operatorname{ang}(\Phi_p-\Phi_q),\qquad
 D(A)=\frac1V\sum_{z}\sum_{i=1}^2\operatorname{ang}(\Phi_{z+e_i}-\Phi_z).
$$
Faces are indexed by their lower-left sites. Neither quantity refers to a preferred absolute magnetic field. In this note $D$ is a mean variation, distinct from distances to uniform fields used elsewhere.

**Theorem 1 (a global comparison under a local smoothness condition).** Set
$$
 \delta=1/50,\quad
 M=10^{17}\delta^{-2}\in\mathbb N,\qquad
 \varepsilon=\frac{\delta^2}{10^5 M^2}.
$$
For all sufficiently large odd $m$,
$$
 \min_{J(A)\le\varepsilon} E(A)=E_2(L),\qquad
 E(A)\ge E_U-708526080\,r^m\quad(J(A)\le\varepsilon).
 \tag{1}
$$
Here $E_2$ is the minimum over the entire class admitting a two-periodic bond gauge. Every minimizer on the left has that gauge and has maximum angular bond distance at most $126976\,r^{(m-1)/2}/((m-1)/2)$ from the uniform family, including gauges and twists. Its energy gain has the sharp leading coefficient of about $4.23$. More strongly, every field with $J\le\varepsilon$ and $E\le E_U$ lies in the [fixed plaquette neighborhood](finite-radius.md).

The numerical constants are conservative, $M\simeq2.5\,10^{20}$ and $\varepsilon\simeq6.4\,10^{-50}$ radians. The conclusion concerns a fixed positive threshold independent of the size. This class contains every admissible uniform field, slow transitions between opposite fields, and arbitrarily large excursions around the flux circle at sufficiently large sizes. In particular **any sequence of unrestricted global minimizers whose maximum adjacent flux jump tends to zero is eventually exactly two-periodic up to gauge**. An unrestricted lower-energy competitor outside the fixed neighborhood must have at least one local jump exceeding $\varepsilon$. No estimate forces all minimizers to obey this regularity condition at present.

**Theorem 2 (unconditional averaged bound).** For every bond field, for any integer $2\le s<L/2$,
$$
 \frac{E(A)}{V}-U_\infty\ge
 \frac1{200V}\sum_p\cos^2\Phi_p-\frac{\pi^2}{(s+1)^2}-s^2D(A).
 \tag{2}
$$
Consequently any sequence with $D(A)\to0$ has limiting inferior energy per site at least $U_\infty$. If such fields are competitive with $E_U$, their mean squared distance to the **set** of two orientations tends to zero. A sharp macroscopic interface shows why this conclusion alone cannot establish a common orientation or a total-energy bound.

Both proofs use the same $\mu_0$ from the [all-uniform-flux supporting line](uniform-mixtures.md). Write $f=f_{\mu_0}$, $\omega_U=\omega_{\mu_0}(\pi/2)$, and $\Omega(H)=\mathrm{Tr}\,f(H)$. We use
$$
 E(A)\ge\Omega(H_A)+\mu_0 N,\qquad \omega_U+\mu_0/4=U_\infty\ge E_U/V .
$$
For a finite contraction $0\le P\le I$ the least possible $\mathrm{Tr}((H-\mu_0)P)$ is $\Omega(H)$. The change in this minimum when a bond changes by a complex number $z$ is at most $|z|$, because the bond difference has one positive and one negative eigenvalue of magnitude $|z|$.

## 1. Localization without a uniform gap for the tested field

For a rectangular set $R$ of sites on the plane in a uniform background $B$, the grand trace of the open restriction is at least $|R|\omega_{\mu_0}(B)$. Indeed, extending a test density matrix by zero gives $0\le P\le\chi_R$. Apply this to the negative spectral part of $H_B-\mu_0$ and discard the nonnegative part. More generally a bound $0\le P\le W^2$ for a real diagonal window $W$ gives the lower bound $\mathrm{Tr}(W^2)\omega_{\mu_0}(B)$ in the same way.

For (2), translate over all sites $z$ a square window $W_z$ on $z+\{0,\ldots,s-1\}^2$, formed from the tensor product of two normalized first Dirichlet sine vectors. Thus $\sum_z W_z^2=I$ and on each neighboring pair $x,y$ the overlap $\sum_z W_z(x)W_z(y)=\cos(\pi/(s+1))$. Let $P$ be any occupied projection. Then $0\le W_zPW_z\le W_z^2$. Since $|P_{xy}|\le1/2$ on distinct sites by $\|P-I/2\|\le1/2$, the sum of the localized grand energies differs from the true trial grand energy by at most $2V(1-\cos(\pi/(s+1)))\le V\pi^2/(s+1)^2$.

Inside each window choose axial gauge relative to constant field $\Phi_z$. Horizontal bonds agree, and the discrepancy of a vertical bond at offset $(a,b)$ is at most the sum of $\operatorname{ang}(\Phi_{z+(i,b)}-\Phi_z)$ for $0\le i<a$. Averaging over $z$ and using horizontal then vertical paths gives at most $s^2D(A)$ for this sum. The change in localized energy per edge is at most that mismatch times the product of the two window weights. These nonnegative vertical weight products sum to at most one for each window. Apply the uniform compression inequality and then the common supporting line at each $z$. This proves (2) with no hypothesis on fluxes or twists.

## 2. Boundary estimates for an almost uniform region with holes

Let $G$ be any subset of the sites, also used as indices of faces. Suppose the faces in $G$ lie within angle $\delta$ of a single sign of $\pi/2$. Keep just the bonds internal to $G$ and call the open restriction $H_G$. Let $b$ be the number of nearest-neighbor edges from $G$ to its complement. Then
$$
 \Omega(H_G)\ge |G|\omega_U+
 9\times10^{-6}\sum_{p\in G}\operatorname{ang}(\Phi_p-\sigma\pi/2)^2
 -10^{11}b-16V\exp(-\lfloor L/4\rfloor/512).
 \tag{3}
$$
The bound is independent of the topology of $G$ and of any flux enclosed in its holes.

To prove (3), prescribe on the infinite plane the periodic fluxes of $G$ and set all other faces equal to the corresponding uniform sign. This defines a connection on the plane even when the mean flux is incompatible with the original torus. Its operator $H'$ satisfies the common gap estimate in the [finite-radius proof](finite-radius.md). In particular every spectral point is at distance at least $1/4$ from $\mu_0$, since the negative levels are either below $-2.4$ or above $-1.5$. The uniform comparison operator has the same property. The sum of the diagonals of $f(H')$ over a period is at least $V\omega_U$ plus the quadratic term in (3) by bulk coercivity.

For $n\ge1$ consider the Bernstein polynomial $p_n(x)=\mathbb E f(-4+8X/n)$, where $X$ is binomial with parameters $n,(x+4)/8$. Concavity gives $p_n\le f$ on $[-4,4]$. At distance at least $1/4$ from $\mu_0$ the error is bounded by $8e^{-n/512}$, since the affine branch agrees in expectation and the error requires crossing the kink. The one-sided binomial tail here follows by applying the exponential moment bound $\mathbb E e^{t(Y-\mathbb E Y)}\le e^{t^2/8}$ to each Bernoulli variable $Y$ and optimizing. The logarithm of the centered moment has second derivative at most $1/4$ by the tilted Bernoulli variance. Take $p_0=-8$.

Let $d$ be the lattice distance in the maximum norm from a site to the opposite set, and take $n=\min(d-1,\lfloor L/4\rfloor)$, with the cap used for infinite distance. Every diagonal walk of length at most $n$ fits in a nonwrapping square of matching fluxes. At sites of $G$, the diagonal of $p_n(H_G)$ equals that of $p_n(H')$. Thus $f(H_G)$ there is bounded below on the diagonal by $f(H')$ with error at most $8e^{-n/512}$. This argument needs no gap of the cut operator. At complementary sites, both $H'$ and the uniform plane operator are gapped and the same polynomial comparison bounds their diagonal difference by $16e^{-n/512}$. Subtract these complementary diagonals from the full period sum.

For finite $d$ a path in the maximum-norm box to a closest point of the opposite set crosses some boundary edge. On each side there are at most $b(2d+1)^2$ such sites at distance $d$, using the endpoint on that side. The total boundary error is bounded by
$$
 32 b\sum_{d\ge1}9d^2 e^{-(d-1)/512}
 \le 32\cdot9\cdot2\cdot513^3 b<10^{11} b .
$$
The cap costs at most $16V e^{-\lfloor L/4\rfloor/512}$. This proves (3).

## 3. Large boxes with small local changes

For $L\ge 2M$ partition each coordinate circle into intervals of lengths between $M$ and $2M$, using $\lfloor L/M\rfloor$ intervals. The products partition both sites and their indexed faces. Suppose $J\le\varepsilon$. Call a box good if all its faces are within $\delta$ of one common sign. If a box contains only faces within $\delta$ of the two signs individually, connectedness and the jump bound force a common sign. Distinct good boxes sharing an edge cannot have opposite signs either. Write $G_+,G_-$ for the unions of good boxes of each sign.

In each remaining box $R$ there is a face at angular distance greater than $\delta$ from the set of both signs. Call its flux $B$. Then $|\cos B|\ge\delta/2$. All faces in the box differ from $B$ by at most $4M\varepsilon$. Axial gauge in the open rectangle gives vertical bond mismatch at most $8M^2\varepsilon$ and matching horizontal bonds. The compression comparison and the uniform supporting line give
$$
 \Omega(H_R)\ge |R|(\omega_U+\delta^2/800-8M^2\varepsilon)
 \ge |R|(\omega_U+\delta^2/1000).
$$
Let $h$ be the number of these remaining boxes. Cutting their perimeters removes at most $8Mh$ bonds, and the sum of the boundary edge counts for $G_+$ and $G_-$ is at most $8Mh$. Applying (3) and the unit cost per cut bond therefore gives
$$
 E(A)-E_U\ge
 h\left[\frac{M^2\delta^2}{1000}-8M(10^{11}+1)\right]
 -32V e^{-\lfloor L/4\rfloor/512}.
 \tag{4}
$$
The bracket exceeds $10^{13}M$. If $h\ge1$, this is strictly positive for sufficiently large $L$. If $h=0$, the connected torus has one common sign and belongs to the fixed neighborhood. All two-periodic minimizers satisfy $J\le8\eta=O(r^{(m-1)/2}/m)$ and thus eventually qualify. The [finite-radius theorem](finite-radius.md) proves (1) and its equality cases.

This proof replaces absolute closeness to uniform flux with a condition on neighboring faces. The required onset and the explicit local threshold are very conservative. A field with a finite jump can evade (4). Establishing that every minimizing field is eventually smooth at this scale, or finding a competing sequence with a sharp defect, remains the outstanding global step.

## 4. A finite local obstruction, including strongly alternating textures

The sign of a nearest-neighbor jump alone need not distinguish a candidate from a rapidly alternating cell. The following criterion includes genuine two-periodic cells as additional local models. On each $3\times3$ square of **plaquettes** measure the least maximum angular error from either of the following patterns:

* A constant angle, with any value.
* A two-periodic repetition of four plaquette angles whose sum is zero modulo $2\pi$.

Take the maximum of these local errors over all translated squares and denote it by $J_3(A)$. Each individual fit may choose its own pattern and parameters.

**Theorem 3.** There exists a size-independent $\varepsilon_3>0$ such that, on all sufficiently large target squares, every field with $J_3(A)\le\varepsilon_3$ and $E(A)\le E_U$ lies in the fixed plaquette neighborhood. Consequently the minimum and rigidity in (1) also hold with this local condition. Every violating sequence, and every sequence of distant unrestricted global minimizers, must contain a $3\times3$ patch at a fixed positive distance from **both** model classes. This threshold is existential.

To prove the assertion, use the [joint chemical-potential certificate](global-cell.md) for both classes. A unit-product four-face pattern always admits a two-periodic gauge on the plane. For example, on the cell torus the product constraint is sufficient by sending the relative fluxes along a spanning tree of the dual graph, starting at the leaves. Each step fixes a leaf plaquette by changing one incident bond, and the root constraint is then automatic. Compactness and continuity give a common positive grand-energy-density margin $b_\delta$ over $\omega_U$ for all templates whose maximum angular distance from either single uniform orientation is at least $\delta/2$. The strictness for constant fields follows from the supporting line. For the periodic class it follows from the strict cell calculation, and continuity holds even at a band crossing since $f$ is continuous.

Choose a fixed even box scale $M'$ so large that $(b_\delta/2)M'>8(10^{11}+1)+1$. Tile as in Section 3 with even lengths between $M'$ and $2M'$ by partitioning the half-lengths. Each allowed box has a finite number of faces. If every contained $3\times3$ patch fits one of the two patterns to an arbitrarily small error, the whole box can be fitted to a single such pattern with an arbitrarily small error. Indeed in the zero-error limit every two-step difference along either axis is zero, since the pair lies in a common patch. The resulting four-face motif is constant or has product one, as witnessed on the first patch. Compactness on each finite box and the finite list of sizes yield a common positive input tolerance for any prescribed output tolerance.

Prescribe a box fitting error below $\min(\delta/2,b_\delta/(4M'))$. In a box outside both good sets the fitted template then has grand density margin at least $b_\delta$. The open compression argument applies because each box is a union of full cells. Axial gauge costs at most $2M'$ times the fitting error per site, leaving margin $b_\delta/2$. Adjacent good boxes cannot have opposite signs once the local tolerance is small, since two-step flux differences are at most twice that tolerance and a two-step pair crosses their common edge. Applying (3) and the perimeter count of (4) proves that any remaining box forces a strict total-energy excess eventually. A fixed neighborhood minimizer has $J_3=0$ by its exact two-periodic gauge. This completes the proof.
