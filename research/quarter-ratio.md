# The quarter-filling bulk constant lies strictly below the linear response

Throughout, $H$ is the unit-hopping operator on the plane. All infima use periodic **face** phases, with no restriction on the period or mean flux. Write $a=-\mu_4$ for the stationary slope in [the quarter-filling proof](global-sos.md), $\Delta=\tau f_{-a}(H)-\tau f_{-a}(H_U)$, $G=\langle\cos^2\Phi\rangle$, $h=\langle 1+\cos(\Phi_f+\Phi_g)\rangle_{f\sim g}$, $d=G+h$. The ratio concerns the grand potential at this fixed slope. A competitor may have occupied density different from $1/4$.

Put $s(D)=\sqrt{4+\sqrt D}$, $x=\sin u$, $y=\sin v$ and $D=16-4(x^2+y^2)$ for independent uniform angles $u,v$. Define
$$
 \chi=-8\langle x^2y^2 s''(D)\rangle,\qquad
 \gamma_4=\inf_{d>0}\Delta/d .
$$

**Theorem 11 (the quarter-flux threshold for quadratic response).** The all-period constant satisfies
$$
 \boxed{0.0011\ \le\ \gamma_4\ <\ 0.003609122\ <\ \chi},
 \qquad 0.0037414437<\chi<0.0037414440. \tag{1}
$$
The exact infimum on $h=0,\ d>0$ is $\chi$, approached at zero amplitude. The infimum of the quadratic response divided by the quadratic defect is also $\chi$. Its only minimizing wave vector is $(\pi,\pi)$ modulo $2\pi$. Nevertheless, with
$$
 \Phi_{ij}=\pi/2+b+(-1)^{i+j}t,\qquad b=t^2/8,
$$
one has $\Delta-\chi d\le -t^4/2000$ for all sufficiently small nonzero $t$. In particular $\chi$ fails as a lower bound even in every fixed uniform neighborhood of the reference. Every sequence approaching $\gamma_4$ satisfies
$$
 \liminf h/d>0,\qquad
 \liminf \langle\cos^4\Phi\rangle/d>0 . \tag{2}
$$
The exact infimum over arbitrary periods and its attainment remain open. [Problem 1](../OPEN_PROBLEMS.md#p1)

Uniform flux with a superimposed checkerboard modulation is an established Hofstadter model studied by [Chang and Yang](https://arxiv.org/abs/cond-mat/0308338). Here the mean field and the modulation amplitude vary together in the test of the energy inequality.

## 1. The flux-rigidity bound for arbitrary periods

Use $K=H^2-4I$, the straight four-step sum $T$, $R=K^2-12I-T$, $U_0=(K-4I)/8$ and $V_0=T/4$. The [spectral comparison and long returns](global-sos.md) give a particularly useful separation. In equation (4) there, replace the scalar multiplier by
$$
 \begin{aligned}
 p(u,v)={}&32.67+86.92u-125.49u^2+72.73u^3-18.13u^4\\
 &+(-45.41-30.78u+31.34u^2)v+34.68v^2 .
 \end{aligned}
$$
The same contact divisions and rational Bernstein test verify the majorization on both spectral branches throughout the original closed slope interval. Integrating each monomial against the paired spectral measure now gives
$$
 \mathcal R_p=\sum_{ij}p_{ij}\tau(U_0^i R V_0^j R).
$$
The placement of the two residuals matters. For the long returns keep the same budgets $B\ge18900$, $b_*\ge120$, $F\le57$, $N\le1266$ in millionths. Since $4(18900-18450)(960-57)>1266^2$, completing the square gives
$$
 10^6\Delta\ge18450h+1920(2h-t_I)-\mathcal R_p, \tag{3}
$$
where $t_I$ is the mean of $\cos(\Phi_1+\Phi_2+\Phi_3)+\sum_{j=1}^3\cos\Phi_j$ along straight triples. This argument uses $2h-t_I\ge0$.

To finish, subtract $1100d$ from the right side of (3). The result is exactly
$$
 \frac{1}{409600000000}\sum_\nu
 \left\langle b_\nu^* A_\nu b_\nu\right\rangle_{\rm sym}. \tag{4}
$$
Use the [integer triangles](../verification/quarter-eight.json). Take all eight-step endpoints $(i,j)$ with $0\le j\le i<8$, $i+j\le8$ even, in lexicographic order. Use the same reverse word order, deletion of duplicate windings, and two parity representatives as in §3 of the [seven-step argument](global-sos.md). Thus each vector entry is $\chi_k-i^{s_k-s_l}\chi_l$ for a remaining character $k$ and its parity representative $l$, with $s_k$ the total winding. Here $i$ in the exponent base denotes the imaginary unit. The fourteen dimensions are
$$
 311,294,285,248,216,138,161,131,68,96,54,41,26,6 .
$$

The [first reconstruction](../tools/verify_quarter_eight.py) forms path polynomials $R,R(K-4I),R(K-4I)^2,TR$. The inner product per site of the first three with each other supplies the terms of degrees zero to four in $u$. Their products with the fourth supply $v,uv,u^2v$ and the norm square of the fourth supplies $v^2$, with the powers of 8 and 4 restored. It suffices to count one endpoint per square orbit with its multiplicity. The [second reconstruction](../tools/audit_quarter_eight.py) uses the other axial gauge, adjoint words and all endpoints. Both compare all 2,629 Laurent classes. Positivity is checked by rounded Schur complements and separately by subtracting integer triangular squares from $10^{28} A_\nu$ and proving strict diagonal dominance with positive diagonal. In particular the $v^2$ term is evaluated exactly. Equations (3)–(4) prove the lower bound in (1). The [construction](../tools/build_quarter_eight.py) is optional.

We will need an estimate for the discrete fields $\Phi=\pm\pi/2$. The long-return part in (3) is independent of the chosen scalar majorant. Use instead the slope-zero row of the [compressed remainder bounds](ten-step.md), which costs at most $77\tau R^2$. In a sign field $t_I=0$ and $\tau R^2\le160h$ by the [exact signed identity](signed-neighborhood.md). Consequently
$$
 10^6\Delta_{\rm sign}\ge(18450+3840-77\cdot160)h_{\rm sign}=9970h_{\rm sign}. \tag{5}
$$

## 2. The exact pure-checkerboard infimum, including changes of occupation

The condition $h=0$ forces $z_g=-\bar z_f$ on every edge, for $z_f=e^{i\Phi_f}$. Thus the phases alternate as in the theorem with $b=0$. Write $z=|\sin t|$ so that $d=z^2$. The [four-site spectrum](global-cell.md) gives positive levels $s(D_z)$ and $\ell(D_z)=\sqrt{4-\sqrt{D_z}}$ where $D_z=D-8zxy$. The first level is always at least 2. Spectral symmetry gives
$$
 \Delta=\tfrac14\langle s(D)-s(D_z)\rangle-P(z),\qquad
 P(z)=\tfrac14\langle(\ell(D_z)-a)_+\rangle .
$$

For positive arguments $s$ has alternating derivative signs starting with $s'>0$. This follows by the chain rule at every order for the two increasing square roots, since every product in derivative order $n$ has sign $(-1)^{n-1}$. Pair $xy$ with $-xy$ in the Taylor series about $D$. The series converges for $z<1$ because $8|xy|\le D$, and the bound passes to $z=1$ by continuity. All surviving terms of the loss are nonnegative. The first two give
$$
 \tfrac14\langle s(D)-s(D_z)\rangle\ge\chi z^2+Cz^4,\qquad
 C=-1024\langle x^4y^4 s^{(4)}(D)/4!\rangle .
$$
Here $-s^{(4)}$ is convex. Under the weight $x^4y^4$ its argument has mean $28/3$, since $\langle x^6\rangle/\langle x^4\rangle=5/6$. Jensen's inequality gives $C\ge-144s^{(4)}(28/3)/4!>0.000546$. The [checkerboard calculation](finite-test.md) encloses $\chi$.

For $xy\le0$ the pocket contribution vanishes. Otherwise it is increasing and convex as a function of $z$ wherever positive, because there $\sqrt{D_z}<4-a^2<1$ and $\ell''(D_z)>0$. Extension by zero preserves convexity. For $z\le3/4$ we have $D_z\ge2$, so $P(z)=0$. The chord to $z=1$ gives $P(z)\le P(1)\max(0,4z-3)\le P(1)z^4$.

For $z=1$ and $xy>0$ write $|x|=\cos p$, $|y|=\cos q$ on $[0,\pi/2]^2$. On the contributing set $\cos p+\cos q>1.94$ using $a>7/4$, so $p,q<0.4$. There $1-\cos p\ge0.49p^2$ and similarly for $q$. With $r^2=p^2+q^2$,
$$
 \sqrt{D_1}/4=\tfrac12\sqrt{(2-\cos p-\cos q)(2+\cos p+\cos q)}
 \ge0.69r .
$$
Thus $\ell(D_1)-a\le1/4-0.69r$. Including the probability $1/2$ for equal signs and extending to the quadrant gives
$$
 P(1)\le\frac{1}{2\pi^2}\frac{\pi}{2}
 \int_0^\infty(1/4-0.69r)_+\,r\,dr
 =\frac{(1/4)^3}{24\pi(0.69)^2}<0.000440 .
$$
The [rational checks](../tools/verify_sharp_response.py) verify these roundings. It follows that
$$
 \Delta\ge\chi z^2+10^{-4} z^4. \tag{6}
$$
The limit at zero amplitude proves sharpness in this family. In particular, increasing the amplitude alone cannot lower the limiting ratio.

## 3. The exact quadratic threshold at all momenta

For a real periodic plaquette increment $u$, write $h^{(2)}(u)=\langle(u_f+u_g)^2/2\rangle_{f\sim g}$ and $d^{(2)}=\langle u^2\rangle+h^{(2)}$. Let $X=(1+\cos k_x)/2$, $Y=(1+\cos k_y)/2$. With Fourier coefficients normalized by the spatial mean, the symbols of $h^{(2)}$ and $d^{(2)}$ are $X+Y$ and $1+X+Y$. Denote by $\mathcal H$ the flux Hessian of the grand potential per site. We claim
$$
 \mathcal H(k)-\mathcal H(\pi,\pi)(1+X+Y)\ge0.023(X+Y). \tag{7}
$$
The corner value is $2\chi$ by §2. Thus the minimum of the quadratic ratio is $\chi$, with only the checkerboard mode giving equality. This includes the homogeneous change of flux. For the identification of that mode by continuity, see the [local expansion](fixed-neighborhood.md).

Here is a certificate for (7) that accounts for the zero at the corner exactly. The [magnetic-walk construction](bulk-stiffness.md) gives the cosine series of the Hessian from the odd part of the occupied projector. Use order 51 instead of 32 and the same coefficient scale $2^{215}$. Keep frequencies $0\le i,j\le12$ in each coordinate. For this polynomial $P(X,Y)$ compare the Bernstein coefficients of
$$
 P-P(0,0)(1+X+Y)
$$
to those of $X+Y$ at bidegree $(16,16)$. The latter coefficient at $(l,m)$ is $(l+m)/16$. The coefficient of $T_i(2X-1)$ in Bernstein position $l$ is
$$
 \binom{16}{l}^{-1}\sum_a(-1)^{i-a}\binom{2i}{2a}\binom{16-i}{l-a},
$$
by taking the real part of $(\sqrt X+i_{\rm im}\sqrt{1-X})^{2i}$ and elevating degree. The corner difference is zero. The smallest ratio of all remaining coefficients exceeds $0.02305672$.

For an even cosine mode with frequencies $(i,j)$ the error after corner subtraction is at most $(1+2\max(i,j)^2)(X+Y)$ times the absolute weight, by $1-\cos(iu)\le i^2(1-\cos u)$. For a full separately even trigonometric polynomial of degree $m$ in each coordinate the same bound with $1+2m^2$ times its supremum follows from the one-variable Markov inequality in each cosine coordinate. The order-$n$ Hessian bound before corner subtraction is
$$
 \tfrac54 m^2(100+6720n)(2/5)^n,\qquad m=4n+4,
$$
as proved in the magnetic-walk appendix. Multiply by $1+2m^2$ and sum from $n=52$ using a ratio below $1/2$. For coefficient rounding in the retained orders replace $(2/5)^n$ by $4^n\cdot4/2^{215}$. In units of $10^{-9}(X+Y)$ the respective costs of discarded frequencies, rounding and the spectral tail are at most $9281,1,7161$. This proves (7) by [integer and rational arithmetic](../tools/verify_sharp_response.py). The same calculation at $k=0$ gives $0.144<\mathcal H(0)<0.146$.

Taylor's estimate in the local expansion has error $O(\|u\|_\infty\langle u^2\rangle)$ uniformly in the period. Hence restricting to nonzero deviations of maximum size at most $\epsilon$ from one constant orientation gives an infimum tending to $\chi$ as $\epsilon\downarrow0$.

## 4. Why a mean shift beats the quadratic threshold

Allow both $b$ and $t$ to vary. Translation gives evenness in $t$. Along the alternating pattern,
$$
 d=\sin^2 t+3\sin^2 b-2\sin^2 b\sin^2 t .
$$
The homogeneous linear term vanishes by the slope equation. The gapped local expansion is differentiable to any fixed order near the origin, since extra derivatives introduce only polynomial factors in the order of the series. Uniformly for $b=O(t^2)$,
$$
 \Delta-\chi d=A b^2+B b t^2+C t^4+O(t^6),\qquad
 A=\mathcal H(0)/2-3\chi,\quad B=\tfrac12\partial_b\partial_t^2\Delta(0,0).
$$
The coefficient $C$ is the one in §2. In particular $A<0.062$. The [mixed derivative calculation](../tools/verify_quarter_mixed.py) gives
$$
 -0.01661<B<-0.01658,\qquad 0.000596<C<0.000597 .
$$
Thus $A/64+B/8+C<-1/2000$, proving the strict local failure in the theorem. The gain arises already within the gapped regime.

For details on $C$, expand $s(12+w)=\sum s_n w^n$ through order 48. For $m_i=\binom i{i/2}$ at even $i$, zero otherwise, the moment of $16\sin^4 u\,(2\cos2u)^i$ is $4m_i-4m_{i+1}+m_{i+2}$. The binomial theorem gives the weighted moments of $w=2\cos2u+2\cos2v$. Since $|s|<3$ on the circle of radius 11 about 12, the omitted contribution to $C$ is bounded by $24\binom{49}4(4/11)^{49}$.

For $B$, use horizontal phase one and upward angle $x(\pi/2+b)+(x\bmod2)(-1)^y t$ at $(x,y)$. A closed walk carries phase $i^m\exp(i m b+i l t)$ for its ordinary and staggered winding sums $m,l$. Its $bt^2$ derivative before division by $2!$ has real part $\Im(i^m m l^2)$. The program propagates the six weights $1,m,l,l^2,ml,ml^2$ with common factor $i^m$. Under either coordinate reflection $m$ changes sign and $l$ is preserved for walks to the origin in this gauge. Rotation by a quarter turn at a site interchanges the two checkerboard choices, so the origin diagonal equals the site mean. Insert the resulting moments into the diagonal expansion of
$$
 -\tfrac14\big(s(12+W)-a\big)
 \left[I+(H^2-4I)(12+W)^{-1/2}\right],
 \qquad W=H^4-8H^2+4I ,
$$
through order 63 in $W$. This is the bipartite even part of the grand potential in the common gap.

For the tail at order $n$, set $m_n=4n+2$. On the square of radius $m_n$ vary $b,t$ on complex circles of radii $1/(16384m_n)$ and $1/16384$, leaving the other bonds unchanged. This gives all relevant closed walks. The two vertical entries per row and column change in total by at most $8/16384$. Telescoping the quartic as in the [local expansion](fixed-neighborhood.md) gives $\|W\|\le4+580\cdot8/16384<4.5$. Cauchy's coefficient bound for $bt^2$ is therefore $60m_n\,16384^3(9/20)^n$. Twice the first omitted bound controls the tail. The calculation is affine in $a$ and uses both endpoints enclosed in §5.

## 5. A rigorous finite-amplitude upper test without a magnetic cell

Let $\rho(u)=(1+iu)/(1-iu)$ and take the two phases specified by
$$
 e^{ib}=\rho(2231/100000),\qquad e^{it}=\rho(3753/10000).
$$
This gives $b\simeq0.04461260$, $t\simeq0.71806732$ in radians. Rational complex phases allow an exact description of the field. A two-site repeat of the faces need not give a periodic bond gauge of that size.

By bipartite symmetry set $J_a(H)=\tau(H-a)_+$, so $\Delta=J_a(H_U)-J_a(H)$. The [walk test](../tools/verify_detuned.py) brackets the stationary root by $a_-=1.755879890978$ and $a_+=1.755879890979$ by the same affine slope series as in [§2 of the bulk proof](global-sos.md), now through order 60. The omitted terms cost at most $1000(4/11)^{61}$, using the original Cauchy bounds. The reference reward is bounded above at $a_-$ and the trial reward below at $a_+$. This use of monotonicity requires no information on occupied density in the trial field.

**A minorant on the full spectral interval.** Write $z=(E-a_+)/6$, $r=7/8$, $N=184$, and define
$$
 2r w=1+r^2-(1+r)^2z^2,\quad
 \epsilon=\frac{(1+r)r^{N+1}}{1-r},\qquad
 q(z)=\frac{(1+r)z}{1+\epsilon}\sum_{j=0}^N r^j P_j(w),
$$
where $P_j$ denotes a Legendre polynomial. We have $|z|\le1$. For $1/15\le |z|\le1$ the argument $w$ belongs to $[-1,1]$. The generating function and $|P_j|\le1$ show that the numerator approximates $\operatorname{sign}z$ within $\epsilon$. For $0<|z|<1/15$, $w>1$ and the series has positive terms and converges at $r$, since $w<(1+r^2)/(2r)$. The partial sum is bounded by the full sum. These facts follow directly by integrating $(w+\sqrt{w^2-1}\cos u)^j$ over uniform $u$ and summing the geometric series. At zero $q=0$. Thus $|q|\le1$ everywhere and
$$
 (E-a_+)_+\ge (E-a_+)(1+q(z))/2.
$$
The mean of the linear term is $-a_+/2$. The other term is an even polynomial in $z$ of degree 370. The checker expands it exactly in $T_j(E/4)$ by the Legendre recurrence and $2T_iT_j=T_{i+j}+T_{|i-j|}$. It checks that the sum of absolute coefficients is below 100.

**Walk error.** For $X=H/4$ the odd moments vanish and
$$
 \tau T_{2j}(X)=2\|T_j(X)\delta_0\|^2-1.
$$
The equality of the two site types follows by rotation as in §4. Use the same axial gauge. Round each upward phase within $1/D_0$ for $D_0=2^{76}$, using the conjugate for downward hopping. This costs at most $1/(2D_0)$ in the norm of $X$. Propagate $v_j=T_j(X)\delta_0$ through $m=N+1=185$ by the three-term recurrence, rounding both components down on the same grid. Each step has additive norm error at most $10(m+1)/D_0$ while the computed vector norm is at most two, since its support lies in the radius-$m$ square. Propagation by the exact recurrence has norm factor at most $j+1$ from the second-kind Chebyshev polynomial $U_j(X)$. Thus the vector error is bounded by $e=10(m+1)^3/D_0<10^{-12}$, which closes the induction, and the moment error by $6e$. The polynomial mean is debited $600e$.

With the exact defect of §4 the outward-rounded bounds are
$$
 J_a(H_U)\le0.243350015939,\qquad J_a(H)\ge0.241772405914,\qquad
 \Delta/d\le0.00360912185 .
$$
The final division uses the full rational bounds before rounding. The recorded run includes a separate numerical comparison at rational flux multiples of $2\pi$. [Run record](../verification/v11-replay.txt) / [Numerical program](../tools/check_quarter_detuning.py)

## 6. Necessary conditions on minimizing sequences

We prove two statements that allow arbitrarily sparse defects and unbounded periods. Throughout, the [relative approximation](finite-test.md) gives, for each $\epsilon>0$, a fixed smooth local function $F$ such that
$$
 |\Delta-\langle F\rangle|\le\epsilon d.
$$
Its value and all first derivatives vanish at each constant well. All constants attached to its finite patch may depend on $\epsilon$. Take limits with the patch fixed before sending $\epsilon$ to zero.

**Vanishing neighbor error.** Suppose $h/d\to0$. Let $Jz=-\bar z$. The edge cost is $|z_g-Jz_f|^2/2$. Replace the patch at $f$ by the alternating extension of $z_f$, writing $P(z_f)$ for the value of $F$ on that patch. Following fixed lattice paths and using that $J$ is an isometry, the mean squared distance between patches is $O_F(h)$. The alternating patch has squared distance $O_F(\cos^2\Phi_f)$ from the nearer constant well. Taylor's formula at the patch, with the derivative controlled by distance to that well, gives
$$
 |\langle F\rangle-\langle P(z_f)\rangle|\le C_F(\sqrt{Gh}+h).
$$
One can use shortest angular distances throughout since they are bounded by $\pi/2$ times chord distance. The same estimate replaces $\langle P(z_f)\rangle$ by $\langle P(Jz_f)\rangle$ by translating one step and using the edge cost. The average of these last two local evaluations is the actual alternating-cell mean at the given phase. By (6) it is at least $(\chi-\epsilon)\cos^2\Phi_f+10^{-4}\cos^4\Phi_f$. Consequently
$$
 \liminf_{h/d\to0}\frac{\Delta-10^{-4}\langle\cos^4\Phi\rangle}{d}\ge\chi .
$$

**Vanishing fourth moment relative to the defect.** Now suppose $\langle\cos^4\Phi\rangle=o(d)$. Round each phase to its nearer well, breaking ties consistently, and write $\Phi_f=\sigma_f(\pi/2+u_f)$ modulo $2\pi$, with $\sigma_f=\pm1$ and $|u_f|\le\pi/2$. Then $\langle u^4\rangle=o(d)$, $\langle u^2\rangle=O(d)$ and $G=\langle u^2\rangle+o(d)$. Unlike rounded neighbors have density $O(d)$, by the triangle inequality applied to the rounded and actual edge costs. Thus the fraction of patches meeting a sign change, including paths to all sites of the patch, is $O_F(d)$. On these patches the mean absolute change of $F$ under rounding is $o(d)$ by Hölder's inequality, since $O_F(d)^{3/4}\langle u^4\rangle^{1/4}=o(d)$.

On every remaining patch use Taylor expansion about its constant sign. We may average $F$ with its conjugated input without changing the error bound. Thus the local quadratic form in the variables $u$ is the same for both signs. The mean absolute cubic error is $O_F(\langle u^2\rangle^{1/2}\langle u^4\rangle^{1/2})=o(d)$. Extending the quadratic form to the discarded patches costs $o(d)$ by Cauchy–Schwarz. Applied also to the defect, this gives
$$
 \langle F\rangle=\langle F(\sigma i)\rangle+Q_F(u)+o(d),\qquad
 d=h_{\rm sign}+d^{(2)}(u)+o(d),
$$
where $Q_F$ is the averaged quadratic Taylor term. Applying the relative approximation to a small multiple of the periodic field $u$ at one uniform well, dividing by the squared multiple and taking its limit gives $Q_F(u)\ge(\chi-\epsilon)d^{(2)}(u)$ by (7). The sign contribution is at least $(0.009970-\epsilon)h_{\rm sign}$ by (5). Letting $\epsilon\downarrow0$ yields
$$
 \liminf_{\langle\cos^4\Phi\rangle/d\to0}
 \frac{\Delta-\chi d-(0.009970-\chi)h_{\rm sign}}{d}\ge0 .
$$
Both limiting inequalities contradict (1) on any subsequence approaching $\gamma_4$ with one of the two fractions in (2) tending to zero. This proves (2). Neither argument puts a positive lower bound on the unnormalized defect density. In particular they do not exclude sparse arrays of defects of finite amplitude. $\square$

## 7. The sharp nonlinear correction with no period bound

Write each phase as $\sigma_f(\pi/2+u_f)$ as in §6. For $0<\delta<\pi/2$ let $\gamma_4(\delta)$ be the infimum of $\Delta/d$ for $d>0$ and $\max|u_f|\le\delta$. This permits the nearer sign to vary independently from face to face. Define the exact constants
$$
 \beta=-B/(2A),\qquad Q_*=C-B^2/(4A)
$$
from §4. The bounds above give $0.060775<A<0.061776$, $0.134<\beta<0.137$ and $-0.000539<Q_*<-0.000515$.

**Theorem 12.** As $\delta\downarrow0$,
$$
 \boxed{\gamma_4(\delta)=\chi+Q_*\delta^2+O(\delta^3).} \tag{8}
$$
For sufficiently small $\delta$ the infimum over fields with a common sign equals $\gamma_4(\delta)$. Optimizing the two-parameter family of Section 4 gives the coefficient of $\delta^2$ in (8).

### 7.1. Removing changes of the nearest sign

Let $\Delta(\sigma,u)$ denote the excess of the indicated field and put $w=h_{\rm sign}$. Smooth $f_{-a}$ from below with an even nonnegative smooth probability kernel supported in $[-10^{-4},10^{-4}]$. By the [relative spectral mass bound](finite-test.md), the smoothed sign-field excess is at least $(0.009970-0.001)w$. The smoothed function agrees with the original one on the entire spectrum when all signs are positive and $\delta$ is small, by the [common-gap estimate](fixed-neighborhood.md).

For the smoothed energy, compare the increment from $(\sigma,0)$ to $(\sigma,u)$ with the increment from $(+,0)$ to $(+,u)$. Their difference is $O(\delta w)$. Indeed expand the smooth function in Chebyshev polynomials. The order-$n$ diagonal is a function of a patch of radius $O(n+1)$, invariant under simultaneous conjugation. The two increments are identical on patches of constant sign. The fraction of other patches is $O((n+1)^2w)$ by covering all sign-changing edges in a patch. The increment on each patch is bounded by $\delta$ times a polynomial in $n$ by the [angular derivative bounds](spectral.md). The smooth coefficients decay faster than every power, which permits summation. Thus for small $\delta$,
$$
 \Delta(\sigma,u)\ge\Delta(+,u)+0.008 w,\qquad
 d(\sigma,u)=d(+,u)+w+O(\delta^2w).
$$
The latter estimate follows directly on unlike edges, where the change of the penalty is exactly $2\cos u_f\cos u_g$. As the common-sign infimum is at most $\chi<0.004$, these estimates prove the common-sign assertion, including the case $d(+,u)=0$.

### 7.2. Uniform expansion in one orientation

For a common positive sign write $\mathcal E(u)=\Delta(+,u)-\chi d(+,u)$. Its quadratic form $\mathcal Q$ has symbol
$$
 q(k)=\mathcal H(k)/2-\chi(1+X+Y)\ge0.0115(X+Y),\qquad q(0)=A .
$$
Put $J=h^{(2)}(u)$ and $U_4=\langle u^4\rangle$. For some fixed integer $m\ge1$, the averaging operator $L$ with multiplier $\ell(k)=((X+Y)/2)^m$ satisfies
$$
 \mathcal Q(u)\ge A\langle(Lu)^2\rangle . \tag{9}
$$
To see this, let $v=(X+Y)/2$. Separate evenness and twice differentiability give $q(k)/A\ge1-K(1-v)$ near zero momentum for some $K>0$. Shrink that neighborhood so that $1-K(1-v)>0$ throughout its closure. On $v_0\le v\le1$ in this range, $v^{2m}\le1-K(1-v)$ for large $m$, by comparison with the chord of the convex power at $v_0,1$. On $0\le v\le v_0$ use $q\ge0.023v$. This proves (9).

Write $\mathcal T_3,\mathcal T_4$ for the cubic and quartic terms, including Taylor factorials. They are absolutely summable linear combinations of averages of translated monomials, with all polynomial moments of the ranges finite. Moreover
$$
 \mathcal E=\mathcal Q+\mathcal T_3+\mathcal T_4+O(\delta U_4).
$$
Here all bounds are independent of the period. For justification, in the local expansion of §4 the order-$n$ term depends on $O((n+1)^2)$ variables. On that patch the local Cauchy estimate in the [fixed-neighborhood proof](fixed-neighborhood.md) bounds the $j$th derivative along any direction by $C_j(3/5)^n(n+1)^j$ times the $j$th power of the maximum local increment. Polarization gives the same type of bound on each coefficient. The number of ordered monomials for $j\le4$ grows only polynomially. For the fifth-order remainder average the fifth power of the local maximum, bounded by $\delta$ times the sum of the fourth powers on the patch. The same estimates imply the differentiability of $q$ used above. The defect itself is local and smooth.

For a displacement $r$ put $s_r=(-1)^{r_1+r_2}$, $u_r(f)=u(f+r)$ and $e_r=u_r-s_ru$. Telescoping along edges gives $\langle e_r^2\rangle\le4|r|_1^2 J$. Translation invariance of the cubic mean yields
$$
 \langle u^2 e_r\rangle=(1-s_r)\langle u^3\rangle/3+O_r(\delta J).
$$
Indeed expand $\langle(s_ru+e_r)^3\rangle=\langle u^3\rangle$ and bound the terms containing at least two errors. It follows that
$$
 \langle u u_r u_p\rangle=
 \tfrac13(s_r+s_p+s_rs_p)\langle u^3\rangle+O_{r,p}(\delta J).
$$
The factor $s_r+s_p+s_rs_p$ is precisely the coefficient of $bt^2$ in this monomial evaluated at $u_f=b+(-1)^{f_1+f_2}t$. Also $\langle u^2 Lu\rangle=\langle u^3\rangle/3+O(\delta J)$ since $\ell(0)=1$ and $\ell(\pi,\pi)=0$. Summing the cubic identities therefore gives
$$
 \mathcal T_3=B\langle u^2 Lu\rangle+O(\delta J).
$$
For quartics replace each $u_r$ successively by $s_ru$. Each error is at most $2|r|_1\sqrt J\,\delta\sqrt{U_4}$ by Cauchy–Schwarz and Hölder. All range factors are polynomial. The remaining constant is obtained on a pure checkerboard, so
$$
 \mathcal T_4=C U_4+O\big(\delta(J+U_4)\big).
$$

### 7.3. The optimal coefficient

Use $\mathcal Q\ge0.0115 J$ to pay all $O(\delta J)$ terms from a fraction $O(\delta)$ of the quadratic form. Apply (9) to the rest and complete the square in $Lu$. This gives
$$
 \mathcal E\ge \left(C-\frac{B^2}{4A(1-O(\delta))}-O(\delta)\right)U_4
 \ge (Q_*-C_0\delta)U_4
$$
for a constant $C_0$. Since $Q_*<0$ and $U_4/d\le\delta^2(1+O(\delta^2))$, the required lower bound follows. For the upper bound take $b=\beta t^2$ and the positive solution of $t+\beta t^2=\delta$. The expansion of §4 gives $\mathcal E=Q_*t^4+O(t^6)$, while $d=t^2+O(t^4)$ and $t=\delta+O(\delta^2)$. This proves (8). $\square$

## Reproduction

The [standard-library replay](../tools/replay.py) accepts the option `--only-ratio`. The [Lean file](../lean/QuarterRatio.lean) checks selected algebraic identities and scalar budgets. [Verification record](../VERIFICATION.md)
