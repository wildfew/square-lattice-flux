# Flux rigidity and finite-size ground states of square-lattice fermions

*Finite sums of squares and determinant reflection*

**Qiwei Zhang**  
3 December 2026

### Abstract

Lieb's 1998 quarter-filling problem asks whether uniform $\pi/2$ flux minimizes the free-fermion energy on a periodic square lattice. For unit-modulus nearest-neighbor hopping, we prove bulk optimality of the uniform $\pm\pi/2$ fields with an explicit positive lower bound on the energy cost per unit flux defect, uniform in the period. On a square torus of side $L\ge512$ divisible by four, every minimizer has uniform flux. For all sufficiently large $L=4k+2$, a nonuniform modulation lowers the energy below the best uniform field by an exponentially small amount. Explicit sums of squares give the bulk bounds at quarter and one-third filling. We prove existence of finite certificates for strict relative bounds on reflection-invariant local energies with finitely many constant wells. The spectral extension applies when the defect controls the mass near the Fermi level. At half filling, the $|b|^{3/2}$ energy cusp under a uniform shift $b$ from $\pi$ flux excludes a two-sided local Laurent approximation with error proportional to the defect. Determinant reflection gives a quantitative lower bound in this gapless case.

**Keywords**  Flux phase, π-flux state, Lieb's optimal flux problem, Harper equation, Hofstadter spectrum, sum-of-squares certificates, reflection positivity, determinant reflection, lattice gauge fields.

## 1. Why a relative bound matters

Lieb [[1]](#ref-1) asked whether a flux of $\pi/2$ through each square minimizes the sum of the lowest quarter of the eigenvalues on a large periodic square lattice. The hopping phases are free, and their moduli are one. On a torus the plaquette fluxes and the two cycle phases determine the field up to gauge. We optimize the cycle phases in both the uniform and unrestricted comparisons.

Every minimizer on a square of side $L\ge512$ divisible by four has uniform flux. For $L=4k+2\ge512$, Theorem 7 bounds the total gain over the best uniform field by $540000(5-\sqrt{24})^{L/2}$. A positive leading coefficient as $L\to\infty$ along $4k+2$ gives strict energy lowering for all sufficiently large squares in that residue class. The proof starts from a bulk defect bound of the form in Theorem 4, which controls deviations from $\pm\pi/2$ and changes of orientation between adjacent squares. This confines the finite minimizers to a neighborhood of the uniform fields, where winding paths determine the finite-size correction.

Consider a wall of fixed thickness crossing a periodic cell of side $M$. Its defect density is of order $M^{-1}$. An error bound on the energy per site that is independent of this density can exceed the wall cost. For a local defect $d$ with spatial mean $\langle d\rangle$, the relevant constant is
$$
 \gamma=\inf_{\langle d\rangle>0}
 \frac{\text{energy density above the reference}}{\langle d\rangle}.
$$
The infimum ranges over periodic fields of all periods. A positive $\gamma$ controls the cost even for arbitrarily dilute defects. We write $\gamma_q=\inf_{d_q>0}\Delta_q/d_q$ at filling $1/q$, where $\Delta_q$ is the excess grand potential per site at the chemical potential specified in §3. A lower bound for $\Delta_q$ also bounds the energy excess at fixed filling.

Reflection positivity settles the qualitative half-filled problem [[2]](#ref-2), [[3]](#ref-3). Goller and Porta give a quantitative bound in terms of the number of zero-flux plaquettes in a $\mathbb Z_2$ gauge field [[4]](#ref-4). For continuous link phases the defect $1+\cos\Phi$ vanishes quadratically as $\Phi$ approaches $\pi$, so the comparison in Theorem 8 must retain a lower bound on that scale.

Away from half filling, uniform-field calculations and perturbation theory identify candidate reference fluxes [[5]](#ref-5), [[6]](#ref-6). Bulk optimality at one-third and quarter filling requires a comparison with spatially varying fields of unrestricted period, including defects of finite amplitude. A magnetic field energy changes the functional being minimized [[7]](#ref-7), while a discrete gauge field restricts the admissible phases [[8]](#ref-8). Here the phases vary on the circle and the occupied fermion levels determine the energy.

In classical lattice systems, redistributing local energies can expose positive local terms [[9]](#ref-9). Miękisz exhibited ground-state measures of lattice gases with no unfrustrated finite-range realization as unique ground-state measures [[10]](#ref-10). Semidefinite hierarchies approximate classical ground-state energy densities [[11]](#ref-11). To retain a lower bound near dilute defects, we control the error relative to the defect. Theorems 1 and 2 give finite certificates for strict relative bounds, a counterpart to finite convergence results in polynomial optimization [[12]](#ref-12). The proof combines Taylor corrections at the reference fields with factorization of a strictly positive Laurent matrix [[13]](#ref-13). The positive bounds at one-third and quarter filling come from the explicit spectral estimates and Gram matrices in §4.

At quarter filling the sharp quadratic cost is attained at the checkerboard wave vector. A mean flux shift of order the squared modulation amplitude lowers the grand-potential ratio below that quadratic value (§6). At half filling a uniform shift creates a $|b|^{3/2}$ cusp, which prevents a two-sided local approximation with an error of order the defect. The determinant comparison provides a lower bound by retaining the high frequencies.

### Results at a glance

Write $z_f=e^{i\Phi_f}$ for the flux through face $f$. The brackets denote spatial means, with equal weights for the two axes in the mean over unordered adjacent faces $f\sim g$.

$$
\begin{aligned}
 d_2&=\langle 1+\cos\Phi_f\rangle,\qquad
 d_3=h_3=\tfrac12\langle |1+z_f+\bar z_g|^2\rangle_{f\sim g},\\
 d_4&=\underbrace{\langle\cos^2\Phi_f\rangle}_{G}
      +\underbrace{\langle1+\cos(\Phi_f+\Phi_g)\rangle_{f\sim g}}_{h_4}.
\end{aligned}
$$

| Filling | Reference flux | Lower bound or leading term | Scope | Status |
|---|---|---|---|---|
| $1/2$ · [Thm. 8](#theorem-8) | $\pi$ | $c_0d_2$, $c_0>1/400$ | Plane, all periods, and tori with both sides even and $\ge4$ | $0.00260347<\gamma_2<0.096$ |
| $1/3$ · [Thm. 3](#theorem-3) | $\pm2\pi/3$ | $0.001\,d_3$ | Plane, all periods | $0.001\le\gamma_3<0.010$ |
| $1/4$ · [Thm. 4](#theorem-4) | $\pm\pi/2$ | $0.0011\,d_4$ | Plane, all periods | $0.0011\le\gamma_4<0.003609122$ |
| $1/4$ · [Thm. 11](#theorem-11) | $\pm\pi/2$ | $\Delta_4^{(2)}\ge\chi d_4^{(2)}$ | All wave vectors | Unique minimizing wave vector $(\pi,\pi)$ modulo $2\pi$ |
| $1/2$ · [Thm. 10](#theorem-10) | $\pi$ | $\Delta_2\sim c_{\rm D}\lvert b\rvert^{3/2}$ | Uniform flux $\pi+b$, $b\to0$ | $c_{\rm D}=\zeta(3/2)/(\sqrt2\,\pi^2)$ |

The bulk ratios use periodic plaquette fields of arbitrary mean flux. The superscript $(2)$ denotes the quadratic term about the reference field. The interval bounds for $\gamma_q$ are derived in the [bulk-ratio appendix](research/ratios.md).

## 2. Finite certificates for relative bounds

Let $\langle\cdot\rangle$ denote the spatial mean on any periodic configuration of circle variables on $\mathbb Z^d$. For a finite nonempty set $S$ of reference values on the unit circle, set $P(z)=\prod_{s\in S}(z-s)$ and
$$
 D=|P(z_0)|^2+\tfrac12\sum_{|e|_1=1}|z_e-z_0|^2.
$$
Use $d_0=D$, or a real reflection-invariant local Laurent polynomial $d_0$ that vanishes at the constant references and satisfies $c\langle D\rangle\le\langle d_0\rangle\le C\langle D\rangle$ for some $0<c\le C$.

<a id="theorem-1" name="theorem-1"></a>

**Theorem 1.** Let $f$ be a real local Laurent polynomial invariant under each coordinate reflection of the lattice sites and zero at every constant reference. Suppose $\gamma=\inf_{\langle d_0\rangle>0}\langle f\rangle/\langle d_0\rangle>-\infty$. For each $b<\gamma$ there are finitely many local Laurent polynomials $v_j$ such that, simultaneously for all periods,
$$
 \langle f-bd_0\rangle=\sum_j\langle|v_j|^2\rangle .
$$
For $f,d_0,P$ over $\mathbb Q(i)$ and rational $b$, there is a positive semidefinite Gram representation over $\mathbb Q(i)$.

### Proof of Theorem 1

First take $d_0=D$. Since the relative ratio is bounded below, $f$ is stationary along constant fields at every well $s$. On the constant field $z=s e^{i\theta}$, the defect is $O(\theta^2)$, so a nonzero linear term in $f$ would make $\langle f\rangle/\langle D\rangle$ unbounded below on one side of $s$. Let $a_j(z)$ be the angular derivative in the local variable $z_j$, evaluated with all variables equal to $z$. Choose the polynomial $r_j$ of degree less than $|S|$ satisfying
$$
 izP'(z)r_j(z)\equiv a_j(z)\pmod{P(z)}.
$$
The roots of $P$ are simple and nonzero, so $izP'(z)$ and $z$ are invertible modulo $P$. The real Laurent polynomial $L_j(z)=\Re(P(z)r_j(z))$ has value zero and angular derivative $a_j$ at the wells. Stationarity gives $\sum_j a_j(s)=0$ for each $s$, so $\sum_j r_j=0$. Subtracting $\sum_j L_j(z_j)$ leaves the spatial mean unchanged. A coordinate reflection only permutes the summands in this correction. We use the resulting representative of $f$, whose value and every first derivative vanish at each well.

#### Reflection and the boundary error

Fix $b<t<\gamma$ and set $F=f-tD$. Let $Q=[-R,R]^d$ contain the support of $F$, with $R\ge1$. Reflect a block of side $M>2R$ periodically in every direction, using the index sequence $0,1,\ldots,M-1,M-1,\ldots,1,0$. The average $B_M$ of $F$ on this reflected configuration is a Laurent polynomial in the $M^d$ block variables. It satisfies $B_M\ge(\gamma-t)D_{\rm ref}$, where $D_{\rm ref}$ is the mean of $D$ on the same extension. The zeros of $D_{\rm ref}$ are the constant wells, and the onsite term of $D$ gives a positive definite angular Hessian there. At a constant well $B_M$ is zero. Thus it has the same zeros and a positive definite Hessian at each.

Averaging $B_M$ over translations of the original block gives
$$
 \langle B_M\rangle=\langle F\rangle+\langle C_M\rangle .
$$
Indeed, translate each center of the reflected configuration to its original site and replace each offset in $F$ by its folded displacement. The fold is $1$-Lipschitz in each coordinate, so all displacements stay in $Q$. Away from the folds the substitution is a coordinate reflection or the identity. Invariance of $F$ makes the difference zero there. The remaining fraction of centers is at most $2dR/M$. The differences at these centers come from a fixed finite set of polynomials on $Q$, each vanishing through first order at the constant wells.

Define $D_Q$ as the average of $|P|^2$ over sites of $Q$ plus, for each positive coordinate direction, the average squared chord over its internal edges. Thus $\langle D_Q\rangle=\langle D\rangle$. The zeros of $D_Q$ are the constant wells on $Q$, and its angular Hessian at each is positive definite. Taylor's theorem near the wells and compactness away from them bound every difference by a constant times $D_Q$. Consequently $|C_M|\le K D_Q/M$ pointwise with $K$ independent of $M$. Take $M$ large enough that
$$
 A_M=(t-b)D_Q-C_M\ge\tfrac12(t-b)D_Q.
$$
Then $\langle f-bD\rangle=\langle B_M\rangle+\langle A_M\rangle$. Both finite polynomials are nonnegative, with exactly the constant wells as zeros and positive definite angular Hessians there.

#### Exact Laurent factorization

For either polynomial, denoted by $h$, enumerate its $N$ variables and set
$$
 v=(P(z_1),z_2-z_1,\ldots,z_N-z_1)^T .
$$
The entries generate the ideal $\mathcal I$ of its constant wells in the complex Laurent ring. Setting all $z_j=z_1$ reduces this to divisibility by $P$. The distinct maximal ideals of these wells are comaximal, so $\mathcal I^2$ is the intersection of their squares. The value and angular derivatives of $h$ vanish at each well, and angular differentiation multiplies the corresponding ordinary derivative by $iz_j\ne0$. Hence $h\in\mathcal I^2$ and $h=v^T C v$ for a Laurent matrix $C$.

On the torus, $\bar v=Uv$ for a diagonal unitary Laurent matrix $U$ with entries $\overline{P(0)}\,z_1^{-|S|}$ and $-1/(z_jz_1)$ for $j\ge2$. Thus $h=v^*U^*Cv$. Since $h$ is real, Hermitian symmetrization gives $h=v^*Bv$ with $B=B^*$. Replacing $B$ by $(B+U^*\bar B U)/2$ also preserves $h$. At a well the angular Jacobian $J$ of $v$ is invertible over $\mathbb C$ and satisfies $\bar J=UJ$. With the new $B$, the matrix $J^*BJ$ is real symmetric and equals half the angular Hessian of $h$. Hence $B$ is positive definite near each well.

The addition $L(\|v\|^2 I-vv^*)$ to $B$ preserves $v^*Bv$. Outside the well neighborhoods both $\|v\|$ and $h/\|v\|^2$ are bounded below by positive constants. In the decomposition along $v$ and perpendicular to it, the latter quotient is the first diagonal entry. The addition increases the perpendicular block by $L\|v\|^2 I$. The Schur complement then gives a positive definite matrix on the whole torus for a sufficiently large integer $L$.

Write this positive matrix as $B(z)=\sum_k B_k z^k$. For $\mathcal J=\{0,\ldots,m-1\}^N$, let $n_k$ count pairs $(\alpha,\beta)\in\mathcal J^2$ with $\beta-\alpha=k$. For $m$ larger than every coordinate frequency, set
$$
 G_{\alpha\beta}=\frac{B_{\beta-\alpha}}{n_{\beta-\alpha}} .
$$
This is an exact Gram matrix for $h$ in the list $z^\alpha v$. The symbol $\sum_k (|\mathcal J|/n_k)B_k z^k$ converges uniformly to $B(z)$ as $m$ grows. Integrating the quadratic form of this symbol on $\sum_\alpha z^{-\alpha}u_\alpha$ with normalized Haar measure gives $|\mathcal J|u^*Gu$. The positive symbol thus gives a positive definite Gram matrix for large $m$.

For rational complex data, take $t$ rational and solve the finite coefficient equations for $h=v^T C v$ over $\mathbb Q(i)$ on the support of any complex solution. All subsequent operations on the Gram data preserve this field. Applying the factorization to $A_M$ and $B_M$ proves the certificate for $D$. For a comparable defect $d_0$, apply the result to $f-bd_0$ with target zero, since
$$
 \langle f-bd_0\rangle\ge(\gamma-b)\langle d_0\rangle
 \ge c(\gamma-b)\langle D\rangle .
$$
Every certificate itself gives a lower bound, so the supremum of the certified constants equals $\gamma$. $\square$

A [rotor example](research/local.md#3-a-sharp-test-on-planar-rotors) attains the sharp ratio with arbitrarily dilute stripes. The [endpoint and support questions](OPEN_PROBLEMS.md#p7) concern how the certificate behaves as $b$ approaches $\gamma$.

<a id="theorem-2" name="theorem-2"></a>

**Theorem 2.** Consider a family of spectral measures with common bounded support. Suppose the Chebyshev moments are spatial means of local reflection-invariant Laurent polynomials whose ranges and angular $C^2$ bounds grow at most polynomially with the order. Assume all reference states have the same moments and that the mass of a fixed neighborhood of $\mu$ is at most $A\langle D\rangle$. Let $\Delta$ be the spectral mean of $f_\mu(x)=\min(x-\mu,0)$ minus its value at a reference state. Suppose $\gamma=\inf_{\langle d_0\rangle>0}\Delta/\langle d_0\rangle>-\infty$. For each $\epsilon>0$ there is a real reflection-invariant local Laurent polynomial $F_\epsilon$, zero at the references, such that
$$
 |\Delta-\langle F_\epsilon\rangle|\le\epsilon\langle d_0\rangle .
$$
For $b<\gamma$, some such $F_\epsilon$ also satisfies $\langle F_\epsilon-(b+\epsilon)d_0\rangle=\sum_j\langle|v_j|^2\rangle$ with finitely many local Laurent polynomials $v_j$. The appendix gives the rational Gram version and the hypotheses under which $\gamma$ can be computed to any prescribed accuracy. [Spectral reduction](research/spectral.md)

**Proof sketch.** Smooth $f_\mu$ within the interval where the spectral mass is controlled. The smoothing error is bounded by the width of the smoothing region times $A\langle D\rangle$. Subtract the constant and first derivatives at the references from each Chebyshev term. The linear corrections cancel in the full series by stationarity along the uniform family. Taylor's theorem bounds the centered terms by a polynomial in the order times $\langle D\rangle$. The rapid decay of the smoothed Chebyshev coefficients then gives a finite relative approximation. Apply Theorem 1 with $0<2\epsilon<\gamma-b$.

## 3. The magnetic problem and the gap test

We use one fermion species. For nearest neighbors of the square lattice put $H_{xy}=e^{iA_{xy}}$ with $A_{yx}=-A_{xy}$ and take all other entries zero. The oriented product of the four hoppings around a face is $z_f=e^{i\Phi_f}$. Plane energies use the spatially averaged diagonal $\tau$. Let $U_q$ denote either uniform flux $\pm2\pi/q$. Their spectral measures agree by complex conjugation. With $\mu_2=0$ and $\mu_3,\mu_4$ as in Theorems 3 and 4, define
$$
 \Delta_q=\tau f_{\mu_q}(H_A)-\tau f_{\mu_q}(H_{U_q}).
$$
The defect $d_q$ is the spatial mean of a local Laurent polynomial. At one-third and quarter filling it is comparable to $\langle D\rangle$ of §2, with $P(z)=z^2+z+1$ and $P(z)=z^2+1$, respectively. Both comparisons follow from the zeros and angular Hessians of the edge penalties. [Defect comparison](research/local.md)

For a uniform field, the Harper equation gives the Hofstadter bands [[14]](#ref-14), [[15]](#ref-15). The Chambers relation expresses the dispersion in the single variable $t=2\cos(qk_x)+2\cos(qk_y)$ [[16]](#ref-16). On finite tori the two cycle phases shift the momentum grids. Xu *et al.* discuss the relation between these boundary conditions and the rational-flux spectrum [[17]](#ref-17).

![Half filling has a zero-energy band contact, while one-third and one-quarter filling have open first gaps](figures/reference-bands.png)

*Figure 1. Reference spectra at the three fillings.* The gap at the Fermi level is open for $q=3,4$. For $q=4$ the two central bands touch above the occupied band. [Plot source](tools/plot_bands.py)

In the $\pi$-flux gauge with vertical phases $(-1)^x$, a two-column Bloch matrix is unitarily equivalent to $2\cos k_x\,\sigma_x+2\cos k_y\,\sigma_z$. Its energies
$$
 E_\pm=\pm2\sqrt{\cos^2 k_x+\cos^2 k_y}
$$
meet linearly when both cosines vanish. Every fixed neighborhood of zero carries positive spectral mass at the reference, where $D$ vanishes. This is the gapless case treated by determinant reflection in §6.

At one third the polynomial $P_3(E)=E^3-6E$ takes values in $[-4,4]$ on the uniform spectrum. The first gap is $(-2,1-\sqrt3)$. At one quarter the polynomial is $P_4(E)=E^4-8E^2+4$, and the first gap is $(-\sqrt{4+\sqrt8},-\sqrt{4-\sqrt8})$. In each gap we choose the chemical potential so that the grand potential is stationary under a uniform flux change.

## 4. Bulk defect bounds and interface tension

<a id="theorem-3" name="theorem-3"></a>

**Theorem 3 (one third).** There exists $\mu_3\in(-1.30170168,-1.30170167)$ such that for every periodic face pattern on the plane
$$
 \boxed{\Delta_3\ge h_3/1000.}
$$
At one-third filling the canonical energy excess satisfies the same bound. The two constant orientations are the only periodic minimizers. [Proof](research/third.md)

<a id="theorem-4" name="theorem-4"></a>

**Theorem 4 (flux-rigidity bound at quarter filling).** There exists $\mu_4\in(-1.7558800,-1.7558798)$ such that for every periodic face pattern on the plane
$$
 \boxed{\Delta_4\ge 0.0011(G+h_4).}
$$
At quarter filling the canonical energy excess satisfies the same bound. The periodic minimizers are the two uniform quarter-flux fields. [Proof](research/quarter-ratio.md)

For an occupation matrix $0\le\Gamma\le I$ with $\tau\Gamma=\rho$, the variational principle gives $\tau H\Gamma\ge\mu_q\rho+\tau f_{\mu_q}(H)$. The filled first band of $U_q$ attains equality at $\rho=1/q$. Subtraction of its energy gives the canonical bounds. Vanishing of the local penalties forces each adjacent pair to be at the same reference flux, and hence the flux is constant.

### Spectral comparison and local squares

Let $T_q$ be the sum of the four straight $q$-step transports. The residual $R_q=P_q(H)-T_q$ vanishes in the uniform field. Direct path enumeration gives $\tau R_3^2=24h_3$ and $\tau R_4^2\le416h_4+16G$. These residuals also control the spectral mass near the chemical potentials. On an eigenvector of $H$ in an interval where $|P_q(E)|\ge4+\eta$, the residual norm is at least $\eta$ times the vector norm, since $\|T_q\|\le4$.

In the finite spectral comparison, pair eigenvectors of self-adjoint $X,Y$ on $V$ sites with weights $|\langle v_x,w_y\rangle|^2/V$. Then $(P(x)-y)^2x^iy^j$ averages to $V^{-1}\operatorname{Tr}(X^i RY^jR)$, where $R=P(X)-Y$. This follows from $\langle v_x,Rw_y\rangle=(P(x)-y)\langle v_x,w_y\rangle$. At one third take $X=H$, $Y=T_3$ and $P=P_3$. At one quarter interpolate in $X=H^2-4I$, with $Y=T_4$ and $P(X)=X^2-12I$. The interpolants match the occupied energy and its first derivative at the uniform inverse branches. The signed remainder multipliers preserve the mixed moments in the pairing.

At one third the rest of a walk enters the strip estimate through its closing phase $Z$. For the local amplitude $B$, a positive Gram form bounds $\Re[(Z-1)B]$ pointwise in $Z$. With $\delta,\xi$ the mean penalties $1-\cos(\text{total flux})$ on a straight triple and a nine-face square, the long-walk estimate and the six-step Gram identity give
$$
 \begin{aligned}
 10^6\Delta_3&\ge5606\delta-14201h_3-950\xi-\mathcal R,\\
 0&\le5606\delta-15201h_3-950\xi-\mathcal R .
 \end{aligned}
$$
The second inequality makes the first right-hand side at least $1000h_3$. At one quarter, a strip bound for the long walks and fourteen eight-step Gram blocks give $10^6\Delta_4\ge1100(G+h_4)$. In both cases the local identities are verified by exact coefficient comparison after translation and square-symmetry averaging. Periodic lifts with rational mean flux suffice for the trace calculation. Continuity of each closed-walk average and uniform polynomial approximation of $f_{\mu_q}$ extend the comparison to arbitrary mean flux. [One-third estimates](research/third.md) · [Quarter-flux estimates](research/global-sos.md)

### The cost of a prescribed interface

**Proposition (straight walls at one quarter).** On an even square torus of side $L$, prescribe flux $+\pi/2$ on $w$ consecutive columns of faces and $-\pi/2$ elsewhere. Let $E_D$ be the sum of the lowest $L^2/4$ levels and $E_U$ the best uniform energy at that filling. As $w,L-w\to\infty$, uniformly in both twists,
$$
 \lim\frac{E_D-E_U}{2L}=\sigma_{\rm wall},
 \qquad 0.04843735<\sigma_{\rm wall}<0.04843767.
$$

Here $G=0$ and $L^2h_4$ counts unlike adjacent face pairs, of which there are $2L$. Cutting the torus into two uniform regions gives a rank bound proportional to the interface length, so polynomial trace limits pass to the grand potential. Maximizing the resulting surface excess over the closed uniform gap enforces fixed particle number. An eight-site formula and integer spectral bounds give the stated interval for the prescribed wall. [Wall calculation](research/straight-walls.md)

## 5. From bulk cost to exact finite decisions

For $q=3,4$, consider $M\times N$ periodic rectangles with $q\mid MN$, aspect ratio at most $K$ and $n=\min(M,N)$. Let $E(A)$ be the sum of the lowest $MN/q$ levels, $E_*$ its unrestricted minimum and $E_U$ its minimum at uniform reference flux $\pm2\pi/q$ with both twists free.

<a id="theorem-5" name="theorem-5"></a>

**Theorem 5 (finite transfer).** There exist $C,c>0$ and $n_0$, depending only on $q,K$, such that for $n\ge n_0$ all fields satisfy $E(A)\ge E_U-Ce^{-cn}$. Every field with $E(A)\le E_U$ is within $Ce^{-cn}$ in maximum bond angle of a uniform reference, up to gauge, twists and orientation. Every minimizer admits a representative whose increment from that reference has periods dividing $q/\gcd(q,N)$ horizontally and $q/\gcd(q,M)$ vertically. [Proof](research/transfer.md)

Smoothing the occupation function and comparing traces of walks shorter than $n$ gives a first estimate on the defect density of a competitive field. Its plaquettes are then close to a single orientation. Their angle deviations sum to a multiple of $2\pi$ whose magnitude is eventually less than $2\pi$, so the sum is zero. A competitive constant field therefore already has reference flux, and $E_U$ is the best energy over all constant plaquette fields for large $n$. Inside the gap neighborhood a convergent sign expansion improves the trace estimate to exponential order. The bulk bound gives strict convexity transverse to gauge directions at fixed twists. Averaging over translations that preserve the reference gauge class gives the period reduction.

The general rectangle proof leaves $n_0,C,c$ implicit. The quarter-filled square proof uses the bulk margin $d_4/2000$ and explicit trace and transverse Hessian estimates to obtain the threshold $512$ for the period reduction and the stated bounds.

<a id="theorem-6" name="theorem-6"></a>

**Theorem 6 (one-third rectangles).** On sufficiently large rectangles with $3\mid MN$ and bounded aspect ratio, a uniform field attains the minimum exactly when both sides are multiples of three. In that case all minimizers are uniform. Otherwise exchange axes to write $M=3a$, $N=3k+r$, $r\in\{1,2\}$. With $R+R^{-1}=4\sqrt2-2$ and $0<R<1$,
$$
 \frac{E_U-E_*}{MN}=\frac{3C_r^2}{4\kappa_3}\frac{R^{2k}}{k^2}(1+O(k^{-1})).
$$
The leading winding currents give
$$
 C_1=\frac{2-2\sqrt2 R}{12\pi\sqrt{3\sqrt2}},\qquad
 C_2=\frac{2\sqrt2-2R}{12\pi\sqrt{3\sqrt2}}.
$$
Here $\kappa_3\ge9/4000$ is the Hessian of the plane occupied energy density in a unit mean-zero variation of the three column phases. The leading coefficient is positive for either residue. The relative error is uniform for each fixed aspect bound. The proof yields strict inequality for large $k$, with the threshold implicit in the error estimate. [Current and energy gain](research/transfer.md)

<a id="theorem-7" name="theorem-7"></a>

**Theorem 7 (one-quarter squares).** For every even $L\ge512$ each minimizer admits a two-periodic bond gauge. If $4\mid L$, every minimizer has flux $\pi/2$ or $-\pi/2$ on every face with a common sign. If $L=2m$ with $m$ odd, let $r_4=5-\sqrt{24}$ and $p=(m-1)/2$. For all link fields and all minimizers respectively,
$$
 E(A)\ge E_U-540000\,r_4^m,\qquad
 \operatorname{dist}_\infty(A_*,U_4)\le3000\,r_4^p/p.
$$
The distance is minimized over gauges, twists and both uniform orientations. As $m$ tends to infinity through odd integers, $(E_U-E_*)/r_4^m$ tends to a positive constant of about $4.23$. Consequently every minimizer is nonuniform on sufficiently large squares with $L=4k+2$. [Proof, limiting constant and optimal twists](research/global-sos.md)

At quarter filling, a one-step translation multiplies the transverse cycle phase of a uniform field by $\exp(\pm iL\pi/2)$. If $4\mid L$, every such translation preserves both twists, so the explicit square proof can average over all translations and recover a uniform field. If $L=4k+2$, averaging uses translations by two in each direction. In the resulting two-periodic cell the leading winding currents couple to the stripe modes. Optimizing these modes and the two twists gives the exponential gain in Theorem 7.

## 6. Half filling and the limits of linear response

### Half filling without a spectral gap

<a id="theorem-8" name="theorem-8"></a>

**Theorem 8 (stability of the half-filled $\pi$-flux state).** For scalar unit-modulus hoppings with periodic face fluxes on the plane,
$$
 \boxed{\Delta_2\ \ge\ c_0 d_2,\qquad c_0=\frac{9\pi-28}{15\sqrt5\,\pi}>\frac1{400}.}
$$
On an $M\times N$ torus with both sides even and at least four, the total half-filled energy excess above the best uniform $\pi$ field is at least $c_0MN d_2$. The minimizers have face products $-1$ and straight cycle products $(-1)^{M/2-1}$ horizontally and $(-1)^{N/2-1}$ vertically. These products specify one gauge class. For the well $S=\{-1\}$, the defect in Theorem 1 satisfies $2d_2\le\langle D\rangle\le18d_2$. [Proof](research/half.md)

Lieb and Loss studied determinant optimization for flux problems on planar graphs [[18]](#ref-18). Here the comparison is at each positive imaginary frequency. Integrating the resulting inequality gives the half-filled energy bound even when the reference bands touch.

<a id="theorem-9" name="theorem-9"></a>

**Theorem 9.** Consider a $d$-dimensional rectangular torus with $d\ge2$ and side lengths $L_j=2m_j\ge4$. In direction $j$, the hopping is a positive amplitude $a_j$ times an arbitrary $U(r)$ link matrix. Let $W_{x,jk}$ be the ordered plaquette product and set
$$
 \Omega=\sum_j a_j-\min_j a_j,\qquad
 \mathcal D=\tfrac12\sum_{x,j<k}a_j^2a_k^2\|I+W_{x,jk}\|_F^2.
$$
For $H_\pi$ with plaquette products $-I$ and straight cycle products $(-1)^{m_j-1}I$ in direction $j$, the following bound holds for all $t>0$.
$$
 \log\frac{|\det(tI+iH_\pi)|}{|\det(tI+iH)|}
 \ \ge\ \frac{2\mathcal D}{t^4}
 \left(\frac{(t^2-5\Omega^2)_+}{t^2+5\Omega^2}\right)^2 .
$$
The half-filled energy excess is at least $c_0\mathcal D/\Omega^3$. Summing over the odd Matsubara frequencies also bounds the positive-temperature grand-potential excess at zero chemical potential. [Determinant comparison](research/half.md)

Reflect across a pair of opposite cuts normal to direction $j$. For the two compressed half-resolvents $X,Y$, the average reflected log determinant gains at least $\|X-Y\|_F^2/[2(1+a_j^2/t^2)^2]$. Choosing a cut pair of maximal defect bounds the mismatch at depth $h$ by $2h+1$ times the boundary mismatch. A Schur recursion then estimates the loss from the deeper layers at high frequency. Maximizing the log determinant plus a trial multiple of the total defect converts the cut estimate into the volume inequality. Integrating the scalar case over frequency proves the torus inequality in Theorem 8.

<a id="theorem-10" name="theorem-10"></a>

**Theorem 10 (the $3/2$ obstruction).** For a uniform deviation $b$ in radians from $\pi$ flux, the half-filled plane energy satisfies
$$
 e(b)-e(0)=c_{\rm D}|b|^{3/2}+o(|b|^{3/2}),\qquad
 c_{\rm D}=\zeta(3/2)/(\sqrt2\,\pi^2).
$$
Consequently the error of any fixed finite-range local Laurent approximation to $\Delta_2$ fails to be $O(d_2)$ even on uniform fields. On such a field the Laurent polynomial is analytic in $b$. An error bounded by a multiple of $d_2=1-\cos b=O(b^2)$ would force the constant and linear Taylor coefficients to vanish, leaving an $O(b^2)$ term.

Tan and Thouless obtained the $3/2$ law by discrete Dirac analysis [[6]](#ref-6). The lattice heat-trace proof uses the closed-walk area law studied by Bellissard *et al.* [[19]](#ref-19) and controls the two-step turns in the scaling limit. The coefficient above is for one species with $b$ measured in radians. [Heat-trace proof](research/dirac.md)

![A uniform flux shift produces a three-halves power law and a divergent cost per unit defect](figures/dirac-response.png)

*Figure 2. Uniform shifts from $\pi$ flux at half filling.* The dashed curves are the $c_{\rm D}|b|^{3/2}$ energy excess and the $2c_{\rm D}/\sqrt{|b|}$ cost per unit defect. The points are finite Bloch-mesh values at positive $b$. [Numerical values](verification/dirac-sites.txt) · [Plot source](tools/plot_half.py)

Reflection makes the low-frequency determinant deficit nonnegative. Keeping $t\ge\sqrt5$ in the scalar unit-hopping model retains the lower bound $c_0d_2$ and gives a smooth spectral function. Theorem 1 supplies a finite sum-of-squares certificate for any strict submargin of $c_0$ after relative approximation of this high-frequency part. In this way the lower bound combines a local certificate with the sign of the omitted frequencies. [One-sided reduction](research/dirac.md#6-a-one-sided-replacement)

### The quarter-filled Hessian and the bulk ratio

At quarter filling the reference gap permits a Hessian in the flux variables. The smallest quadratic ratio occurs at the alternating mode. A uniform shift coupled to that mode lowers the full ratio.

<a id="theorem-11" name="theorem-11"></a>

**Theorem 11 (the quarter-flux threshold for quadratic response).** Let $u,v$ be independent uniform angles and put $s(D)=\sqrt{4+\sqrt D}$, $x=\sin u$, $y=\sin v$ and $D=16-4(x^2+y^2)$. Then
$$
 \gamma_4<0.003609122<0.0037414437<
 \chi:=-8\langle x^2y^2s''(D)\rangle<0.0037414440.
$$
The infimum of $\Delta_4/d_4$ on $h_4=0,\ d_4>0$ equals $\chi$. The quadratic quotient has minimum $\chi$ at the unique wave vector $(\pi,\pi)$ modulo $2\pi$. For $\Phi_{ij}=\pi/2+t^2/8+(-1)^{i+j}t$ and sufficiently small nonzero $t$,
$$
 \Delta_4-\chi d_4\le -t^4/2000 .
$$
Along every sequence approaching $\gamma_4$, both $h_4/d_4$ and $\langle\cos^4\Phi\rangle/d_4$ have strictly positive lower limits.

Chang and Yang studied the Hofstadter spectrum with a checkerboard modulation [[20]](#ref-20). The comparison on $h_4=0$ includes changes of occupation as the amplitude grows. A mixed third derivative gives the improvement when the mean flux varies with that amplitude. The strict upper bound on the grand-potential ratio at $\mu_4$ uses $\Phi_{ij}=\pi/2+b+(-1)^{i+j}t$ with $\tan(b/2)=2231/100000$ and $\tan(t/2)=3753/10000$. A polynomial minorant on the full spectral interval certifies the trial value. [Quarter-flux comparison](research/quarter-ratio.md)

<a id="theorem-12" name="theorem-12"></a>

**Theorem 12 (sharp small-amplitude law).** Restrict $\gamma_4$ to fields for which every phase is within angular distance $\delta$ of either reference phase. The signs may vary and the periods are unrestricted. Then
$$
 \gamma_4(\delta)=\chi+Q_*\delta^2+O(\delta^3),\qquad
 -0.000539<Q_*<-0.000515 .
$$
Let $A,B,C$ be the coefficients of $b^2,bt^2,t^4$ in $\Delta_4-\chi d_4$ at $\Phi_{ij}=\pi/2+b+(-1)^{i+j}t$. Then $Q_*=C-B^2/(4A)$. The choice $b=-Bt^2/(2A)$ with $t+b=\delta$ attains the displayed correction. For small $\delta$ the cost of changes of orientation reduces the infimum to fields near a common sign. Estimates on the cubic and quartic forms then give the expansion uniformly in the period. [Small-amplitude expansion](research/quarter-ratio.md#7-the-sharp-nonlinear-correction-with-no-period-bound)

## 7. Growing boxes and open questions

The bulk lower bounds extend to arbitrary link phases restricted to an open rectangle $\Lambda$. Periodize the bonds by adding seams. The plane spectral trace per cell of this lift is the average of the finite spectral traces over both Bloch twists. In each fiber the seams change the matrix by trace norm $O(|\partial\Lambda|)$. The variational formula for $\operatorname{Tr} f_{\mu_q}$ gives the same bound on the change in grand potential. All interior defect terms agree with those of the periodized field. If $N$ is a nearest integer to $|\Lambda|/q$ and $D_{q,\Lambda}$ is the sum of the interior defect terms in the normalization of §1, then
$$
 E_N(H_\Lambda)-|\Lambda|e(U_q)
 \ \ge\ c_qD_{q,\Lambda}-C|\partial\Lambda|,
 \qquad (c_2,c_3,c_4)=(c_0,0.001,0.0011).
$$
Indeed, $E_N(H_\Lambda)\ge\mu_qN+\operatorname{Tr}f_{\mu_q}(H_\Lambda)$ and $e(U_q)=\mu_q/q+\tau f_{\mu_q}(H_{U_q})$. Rounding $|\Lambda|/q$ changes the chemical potential term by a bounded amount. The comparison controls defects of positive density along growing boxes. Identifying nonperiodic ground states with zero defect density requires a local energy comparison.

The exact all-period ratios remain open. At one quarter the trial field suggests minimizing over its mean flux and modulation amplitude together. Does that family attain the unrestricted infimum? At half filling, does the lower bound from the high-frequency integral approach the sharp ratio as the cutoff tends to zero? [Open problems](OPEN_PROBLEMS.md)

### Proof data

The linked appendices contain the spectral reduction and the proofs of the flux theorems. The Gram matrices, exact coefficient checks and interval calculations are included with the source. The [verification record](VERIFICATION.md) identifies the analytic steps, the exact computations and the individual identities checked in Lean.

### Use of AI

OpenAI Codex assisted with the literature search, development and review of proofs, preparation of the manuscript, and execution of the computational checks. The author takes full responsibility for the accuracy and integrity of the manuscript, including material prepared with AI assistance.

## References

[BibTeX for all references](references.bib)

<a name="ref-1"></a>

[1] E. H. Lieb, [Optimal flux for the quarter-filled band](https://web.math.princeton.edu/~aizenman/OpenProblems_MathPhys/9802.OptFlux.html), *Open Problems in Mathematical Physics* (15 September 1998), accessed 3 December 2026.

<a name="ref-2"></a>

[2] E. H. Lieb, [Flux phase of the half-filled band](https://doi.org/10.1103/PhysRevLett.73.2158), Phys. Rev. Lett. **73**, 2158 (1994).

<a name="ref-3"></a>

[3] N. Macris and B. Nachtergaele, [On the flux phase conjecture at half-filling: An improved proof](https://doi.org/10.1007/BF02199361), J. Stat. Phys. **85**, 745 (1996).

<a name="ref-4"></a>

[4] L. Goller and M. Porta, [Stability of the π-flux phase for ℤ₂ lattice gauge theory coupled to fermionic matter](https://doi.org/10.1007/s10955-026-03617-y), J. Stat. Phys. **193**, 60 (2026).

<a name="ref-5"></a>

[5] Y. Hasegawa, Y. Hatsugai, M. Kohmoto, and G. Montambaux, [Stabilization of flux states on two-dimensional lattices](https://doi.org/10.1103/PhysRevB.41.9174), Phys. Rev. B **41**, 9174 (1990).

<a name="ref-6"></a>

[6] Y. Tan and D. J. Thouless, [Total energy for fermions on a two-dimensional lattice in a magnetic field](https://doi.org/10.1103/PhysRevB.46.2985), Phys. Rev. B **46**, 2985 (1992).

<a name="ref-7"></a>

[7] D. C. Morse and T. C. Lubensky, [Incommensurate flux phases on a square lattice](https://doi.org/10.1103/PhysRevB.42.7994), Phys. Rev. B **42**, 7994 (1990).

<a name="ref-8"></a>

[8] C. Prosko, S.-P. Lee, and J. Maciejko, [Simple ℤ₂ lattice gauge theories at finite fermion density](https://doi.org/10.1103/PhysRevB.96.205104), Phys. Rev. B **96**, 205104 (2017).

<a name="ref-9"></a>

[9] P. Ronceray and B. Le Floch, [Range of geometrical frustration in lattice spin models](https://doi.org/10.1103/PhysRevE.100.052150), Phys. Rev. E **100**, 052150 (2019).

<a name="ref-10"></a>

[10] J. Miękisz, [An ultimate frustration in classical lattice-gas models](https://doi.org/10.1023/A:1023264004272), J. Stat. Phys. **90**, 285 (1998).

<a name="ref-11"></a>

[11] N. Paul and G. Refael, Bootstrapping ground state properties of classical frustrated magnets, [arXiv:2605.06784](https://arxiv.org/abs/2605.06784) (2026).

<a name="ref-12"></a>

[12] J. Nie, [Optimality conditions and finite convergence of Lasserre’s hierarchy](https://doi.org/10.1007/s10107-013-0680-x), Math. Program. **146**, 97 (2014).

<a name="ref-13"></a>

[13] J. S. Geronimo and M.-J. Lai, [Factorization of multivariate positive Laurent polynomials](https://doi.org/10.1016/j.jat.2005.09.010), J. Approx. Theory **139**, 327 (2006).

<a name="ref-14"></a>

[14] P. G. Harper, [Single band motion of conduction electrons in a uniform magnetic field](https://doi.org/10.1088/0370-1298/68/10/304), Proc. Phys. Soc. A **68**, 874 (1955).

<a name="ref-15"></a>

[15] D. R. Hofstadter, [Energy levels and wave functions of Bloch electrons in rational and irrational magnetic fields](https://doi.org/10.1103/PhysRevB.14.2239), Phys. Rev. B **14**, 2239 (1976).

<a name="ref-16"></a>

[16] W. G. Chambers, [Linear-network model for magnetic breakdown in two dimensions](https://doi.org/10.1103/PhysRev.140.A135), Phys. Rev. **140**, A135 (1965).

<a name="ref-17"></a>

[17] Q.-R. Xu, E. Cobanera, and G. Ortiz, [Bloch and Bethe Ansätze for the Harper model: A butterfly with a boundary](https://doi.org/10.1103/PhysRevB.104.165140), Phys. Rev. B **104**, 165140 (2021).

<a name="ref-18"></a>

[18] E. H. Lieb and M. Loss, [Fluxes, Laplacians, and Kasteleyn’s theorem](https://doi.org/10.1215/S0012-7094-93-07114-1), Duke Math. J. **71**, 337 (1993).

<a name="ref-19"></a>

[19] J. Bellissard, C. J. Camacho, A. Barelli, and F. Claro, [Exact random walk distributions using noncommutative geometry](https://doi.org/10.1088/0305-4470/30/21/001), J. Phys. A **30**, L707 (1997).

<a name="ref-20"></a>

[20] M.-C. Chang and M.-F. Yang, [Energy spectrum of Bloch electrons under checkerboard field modulations](https://doi.org/10.1103/PhysRevB.69.115108), Phys. Rev. B **69**, 115108 (2004).
