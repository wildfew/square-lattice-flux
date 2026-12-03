# Quarter-flux energy bounds, two-dimensional modulations and stationary fields

Write $L=2m$ with $m\ge3$ odd. Use the isotropic unit-hopping model and magnetic seam of the [square-torus paper](even-square-flux.md). The two boundary twists $\alpha,\beta$ vary independently. The vertical phases also carry the column modulation $\epsilon(-1)^x$, with unrestricted real amplitude. The two plaquette fluxes are $\pi/2\pm2\epsilon$. Let $U_m$ be the best uniform-quarter-flux energy per site, $S_m$ the least energy in this entire alternating-column family, and $\delta_m=e(0,\pi/2,0)-U_m$. The last argument of $e$ in this document will be $d=\sin(2\epsilon)$, which gives the same zero-amplitude reference. Define

$$
r=5-\sqrt{24},\qquad R=2\sqrt6/\pi,\qquad p=(m-1)/2.
$$

**Theorem.** There is a strictly positive stiffness $\kappa$, given by the real integral (3) below, such that

$$
U_m-S_m=\left(\frac{R}{8\kappa}-1+o(1)\right)\delta_m,\qquad
\delta_m\sim\frac{\sqrt{96}}{16\pi}\frac{r^m}{m^2}. \tag{1}
$$

The coefficient is positive. Every sequence of family minimizers satisfies $\sin^2\alpha\to0$, $\sin^2\beta\to1$, and $d=-j_m\sin\beta/(2\kappa)+o(|j_m|)$, where $j_m=\partial_\epsilon e(0,\pi/2,\sin(2\epsilon))|_0$. For every odd $m\ge3$ and every minimizing triple, one has the explicit bounds

$$
|d|\le60\sqrt{11}\,r^p,\qquad 0\le U_m-S_m\le90\sqrt{11}\, r^{2p}. \tag{2}
$$

In particular both plaquette fluxes are within angular distance $30\pi\sqrt{11}\,r^p$ of a common sign of $\pi/2$. At infinite volume the unique optimal $d$ in this family is zero. The unrestricted optimum over independent phases on all bonds can have a larger gain than (1).

## Global convexity in the amplitude

Put $s=\sin t$, $w=14+2\cos u-4s^2$. The four-site characteristic polynomial is

$$
p_d(z)=z^4-(8-4sd)z^2+4(s-d)^2+2-2\cos u.
$$

For every $u,t,d$ with $|d|\le1$, one has $p_d(-\sqrt2)=-10+4s^2+4d^2-2\cos u\le0$, strictly for $|d|<1$. The point $-\sqrt2$ therefore separates the bottom eigenvalue from the second eigenvalue simultaneously in every block, including equality by continuity. Filling one state per block gives the energy for all amplitudes. Its eigenvalue is

$$
z(u,t,d)=-\sqrt Q,\quad Q=4-2sd+W,\quad
W=\sqrt{w-8sd-4(1-s^2)d^2}.
$$

For interior $d$, $W>0$ and $Q\ge2$. Differentiation gives

$$
W''=-\frac{4(1-s^2)}{W}-\frac{16(s+(1-s^2)d)^2}{W^3},\qquad
z''=\frac{(Q')^2}{4Q^{3/2}}-\frac{W''}{2\sqrt Q}.
$$

Here primes are $d$ derivatives. Since $W\le\sqrt{24}<5$ and $Q<11$, it follows that $z''\ge2(1-s^2)/(5\sqrt{11})$. The average of $1-s^2$ on every shifted $m$-point $t$ grid is $1/2$. The energy $e$ is one quarter of the average of $z$ on the two grids. Hence $e''\ge c_0=1/(20\sqrt{11})$ uniformly in twists and sizes. This strong convexity extends to the closed amplitude interval by continuity. For every fixed pair of twists the minimizing $d$ is unique. If $b=\partial_d e(\alpha,\beta,0)$, it has $|d|\le |b|/c_0$ by monotonicity of the derivative, including the endpoint case. Its energy decrease relative to $e(\alpha,\beta,0)$ is at most $b^2/(2c_0)$ by minimizing the supporting quadratic.

In the continuum average, $t\mapsto t+\pi$ changes the sign of $s$ and interchanges $d$ with $-d$. The continuum energy is even, and the same curvature bound proves $e_\infty(d)-e_\infty(0)\ge c_0d^2/2$. Its curvature at zero is

$$
\kappa=\frac14\int_0^{2\pi}\!\int_0^{2\pi}
z''(u,t,0)\,\frac{du\,dt}{(2\pi)^2}. \tag{3}
$$

One has $c_0\le\kappa\le1/8$. For the upper bound, the occupied projection at zero amplitude is an admissible trial projection at $\epsilon$. The phase remainder after subtracting its linear term has operator norm at most $\epsilon^2$ because each row contains two varying vertical bonds. Thus $e(\epsilon)\le e(0)+e'_\epsilon(0)\epsilon+\epsilon^2/4$ in the original amplitude. The energy has second derivative at most $1/2$ in $\epsilon$ at zero. The substitution $d=\sin(2\epsilon)$ multiplies the $d$ curvature by four. The bound passes to (3) by quadrature. In particular $R/(8\kappa)-1\ge R-1>0$.

## An explicit estimate for every size

Use $h(w)=2(1+2/\sqrt w)/\sqrt{4+\sqrt w}$ as in the [Fourier coefficient formula, §4](even-square-flux.md). For $s_0>0$ one has $-\operatorname{Im} h(-s_0+i0)>0$: the first factor $1-2i/\sqrt{s_0}$ and the inverse square root of $4+i\sqrt{s_0}$ have positive real and negative imaginary parts. Thus its cut integral yields $|c_k^h(C)|\le r^{k-1}|c_1^h(C)|\le2r^{k-1}$ for $10\le C\le14$, $k\ge1$. The last inequality follows from $|h(w)|<2$ on $8\le w\le16$. For arbitrary twists the current series in §3 of the square-torus paper has $\sin(a\beta)$ in place of $\sin(a\pi/2)$ for each positive odd winding $a$ and takes its horizontal coefficient average on the shifted $u$ grid. Since $b$ is half the $\epsilon$ derivative, summing the geometric series gives

$$
|b|\le\frac{1+r}{4r(1-r^m)}r^p<3r^p.
$$

For the last bound one can use $1/10<r<11/100$. The curvature comparison and the uniform-sector minimality of $U_m$ now give (2). The distance of the plaquette pair to the nearer common uniform sign is $\arcsin|d|\le(\pi/2)|d|$.

The same integral gives a bound with the sharp power of $m$ and an explicit constant at every size:

$$
|b|\le42r^p/p,\qquad L^2(U_m-S_m)\le6{,}350{,}400\sqrt{11}\,r^m. \tag{2a}
$$

Here are details of the uniform prefactor. For $k=p,p+1$, first integrate $0<s_0<1$ in the cut formula. With $v$ the signed distance from $u$ to $\pi$, one has $C(u)-10\ge4v^2/\pi^2$. On $10\le C+s_0\le15$, $(\log r)'=-1/D\le-1/15$. Thus the $k$th power in the integrand is at most $r^k\exp[-k(s_0+4v^2/\pi^2)/15]$. On any shifted grid the mean of the Gaussian factor in $v$ is at most $2/m+\sqrt{15\pi}/(4\sqrt{k})<4/\sqrt{k}$, by bounding each monotone half with its integral plus one end term. Here $k\le m^2$. The cut density has $|h(-s_0+i0)|\le 1+2/\sqrt{s_0}\le3/\sqrt{s_0}$ and $D(C+s_0)>9$. Integration bounds this part of the averaged coefficient by $4\sqrt{15\pi}\,r^k/(3\pi k)<4r^k/k$. For $s_0\ge1$, retaining one kernel power bounds the contribution by $2r(11)^{k-1}$. The ratio $\eta=r(11)/r\le\exp(-1/11)\le11/12$ follows by integrating $-1/D$ over $[10,11]$. As $k\eta^k\le1/(1-\eta)$ and $r(11)>1/11$, the tail is at most $264r^k/k$. Combining gives $|\bar c_k^h|\le270r^k/k$. In $b$, the first two coefficients contribute at most $270(1+r)r^p/(8p)$, and the remaining windings contribute at most $3r^{p+m}\le3r^p/p$. This proves the bound on $b$. Use $b^2/(2c_0)$, $m/p\le3$ and $1/r<10$ for the total-energy assertion.

## Optimizing the two independent boundary twists

Let $J_m=|j_m|$. With uniform absolute remainders in both angles the twist penalty and the linear response satisfy

$$
\begin{aligned}
e(\alpha,\beta,0)-U_m&=\delta_m(\sin^2\alpha+\sin^2\beta)+o(\delta_m),\\
b(\alpha,\beta)&=\tfrac12 j_m\sin\beta+o(J_m).
\end{aligned} \tag{4}
$$

To verify these expansions, first hold $\alpha$ fixed and vary $\beta$. After vertical grid averaging the first nonconstant term of the energy is $(1/2)\bar c_m^f\cos(2\beta)$, while the first term in $b$ is $(1/8)(\bar c_p^h-\bar c_{p+1}^h)\sin\beta$. Here each bar uses the shifted $u$ grid. The estimates in §4 of the [square-torus paper](even-square-flux.md) apply uniformly to these shifts. In the rescaled Gaussian coordinate every grid spacing is $2\pi\sqrt{k}/m$ irrespective of its offset. The Riemann sums on a bounded interval converge uniformly in the offset by uniform continuity, with uniformly bounded Gaussian tails. The other Fourier terms of the cost are $O(r^{2m})$ and those of $b$ are $O(r^{p+m})$. The unmodulated spectra are symmetric in the two twists by the block expression $f(12+2\cos u+2\cos(2t))$ and the permutation of the vertical grid by doubling modulo $m$. This gives the horizontal penalty in (4). At $\beta=\pi/2$, $\alpha=0$, the definitions fix the normalization of both equivalents. The same calculation gives $J_m^2/\delta_m\to R$.

For fixed twists the unique optimal $d$ is $O(J_m)$ uniformly by (4) and strong convexity, and thus lies in the interior for large $m$. On a fixed neighborhood of zero the band formula is smooth with uniformly bounded first three $d$ derivatives. The finite-grid curvature at zero converges uniformly in the twists to (3) by continuity of the integrand. Consequently the first-order condition gives $d=-b/\kappa+o(J_m)$ and the energy at that amplitude is $e(\alpha,\beta,0)-b^2/(2\kappa)+o(J_m^2)$ uniformly, including twists for which the leading derivative vanishes. After division by $\delta_m$ the resulting energy, relative to $U_m$, converges uniformly to

$$
\sin^2\alpha+\left(1-\frac{R}{8\kappa}\right)\sin^2\beta.
$$

Compactness, the strictly negative second coefficient, and uniform convergence prove (1) and the assertions about every minimizing sequence. In particular for any fixed $0<\eta<R/(8\kappa)-1$ the restricted gain lies between $(R/(8\kappa)-1-\eta)\delta_m$ and $(R/(8\kappa)-1+\eta)\delta_m$ for all sufficiently large odd $m$. This is a two-sided bound for simultaneous minimization over both twists and all amplitudes in the stated family. The proof supplies the same lower bound on the unrestricted gain. Its curvature argument controls just the alternating-column direction, so it gives no unrestricted upper or rigidity bound.

## Two perpendicular modulations improve the unrestricted lower bound

Allow an additional row-alternating phase on horizontal bonds, independently of the column-alternating phase on vertical bonds, and put $d=(\sin(2\epsilon_x),\sin(2\epsilon_y))$. Let $D_m$ be the minimum per site in this family over both twists and over the full closed disk $|d|\le1$, using the Euclidean norm. Then

$$
U_m-D_m=2\left(\frac{R}{8\kappa}-1+o(1)\right)\delta_m. \tag{4a}
$$

This doubles the leading energy improvement furnished by the optimized one-direction family. It gives the same lower bound on the unrestricted gain. For every $m\ge3$ odd, the disk gain in **total** energy and all its minimizing amplitudes satisfy

$$
L^2(U_m-D_m)\le\frac{635{,}040}{c_2}r^m,\qquad
|d|\le\frac{42\sqrt2}{c_2}\frac{r^p}{p},\qquad c_2=\frac1{700\sqrt{14}}. \tag{4b}
$$

To derive the block, use a $2\times2$ magnetic cell. Let the positive horizontal bonds of the background be one except at odd $x$, where they equal $(-1)^y$, and let the positive vertical bonds be one at even $x$ and $i$ at odd $x$. Their plaquette holonomy is $i$ everywhere. Multiply these bonds by $e^{i\epsilon_x(-1)^y}$ and $e^{i\epsilon_y(-1)^x}$ in the respective directions. The coordinates $a=(2\pi i+\alpha)/m$, $b=(2\pi j+\beta)/m$ are the two Bloch angles; the index $i$ in the numerator here is an integer. This background has the same uniform-twist reference as the first part of the paper because at zero twist its two reference cycles along $y=0$ and $x=0$ have unit holonomies.

Write $s=(\sin a,\sin b)$. With $A=(0,0),D=(1,1)$ on one sublattice and $B=(1,0),C=(0,1)$ on the other, the off-diagonal block has first row $(X_0,Y_0)$ and second row $(\overline{Y_1},\overline{X_1})$. The four amplitudes are

$$
\begin{split}
X_0&=2e^{-ia/2}\cos(a/2+\epsilon_x),\quad X_1=2i e^{-ia/2}\sin(a/2-\epsilon_x),\\
Y_0&=2e^{-ib/2}\cos(b/2+\epsilon_y),\quad Y_1=-2e^{-ib/2}\sin(b/2-\epsilon_y).
\end{split}
$$

Its squared Hilbert–Schmidt norm is $8-4s\cdot d$ and its determinant is $2(s_y-d_y)-2i(s_x-d_x)$. Squaring the block Hamiltonian gives the polynomial

$$
z^4-(8-4s\cdot d)z^2+4|s-d|^2.
$$

At $z=-\sqrt2$ it takes the value $-12+4|s|^2+4|d|^2\le0$ on the disk. Thus the lowest band is occupied everywhere there. Its eigenvalue is $z=-\sqrt{Q}$ with $Q=T+W$, $T=4-2s\cdot d$, and $W=\sqrt{T^2-4|s-d|^2}$. The pair $(T,2(s-d))$ belongs to the future Lorentz cone because $T$ is half the sum of the two nonnegative squared singular values, and $2|s-d|$ is their geometric mean. On this cone $\sqrt{T^2-|x|^2}=\inf_{|v|<1}(T-v\cdot x)/\sqrt{1-|v|^2}$, as follows by scalar minimization with $v$ parallel to $x$. This is a concave function of the affine arguments. The increasing concavity of the outer square root now yields joint convexity of $z$ in $d$.

For a unit vector $h$ in amplitude space the second derivative of $W$ is at most $4((s\cdot h)^2-1)/W$, by differentiating its quadratic radicand and dropping a negative square. On the subset $|s_x|,|s_y|\le1/2$ this is at most $-2/W$. On the disk $W\le T<7$, $Q<14$. Hence $\partial_h^2 z\ge1/(7\sqrt{14})$ on this subset; the other nodes have nonnegative curvature. Each shifted odd-$m$ sine grid has at least $\lfloor m/3\rfloor$ indices with $|\sin a|\le1/2$, since its values of $a$ modulo $\pi$ form a uniform grid. This fraction is at least $1/5$. Including the factor $1/4$ in the energy yields the uniform lower Hessian bound $c_2I$. Initially this calculation is in the interior of the disk, where the separator is strict; it extends as a strong convexity inequality to its closed boundary.

By symmetry of the block formula the two components of the linear response at $d=0$ are $j_m(\sin\alpha,\sin\beta)/2+o(|j_m|)$ uniformly. Each satisfies $|\partial_{d_i} e|\le42r^p/p$ by (2a). Independent shifts $a\mapsto a+\pi$ and $b\mapsto b+\pi$ in the continuum average show that it is even in each component of $d$ separately. The bulk Hessian at zero hence has zero mixed entry and equals $\kappa I$ by the one-direction calculation. In particular the continuum energy on this disk exceeds its uniform value by at least $c_2|d|^2/2$. Strong convexity implies $|d_{\min}|\le|\nabla e(0)|/c_2$ and limits the energy decrease at fixed twists to $|\nabla e(0)|^2/(2c_2)$. Multiplying by $4m^2$ and using $m/p\le3$, $1/r<10$ proves (4b). In particular one common choice of sign of $\pi/2$ is within $(\pi/2)(|d_x|+|d_y|)$ of all plaquette fluxes for these fields.

For large $m$ every minimizer lies in the interior. Uniform continuity of the Hessian on a fixed small neighborhood and the derivative bound give the minimized energy at each twist as $e(\alpha,\beta,0)-|\nabla e(0)|^2/(2\kappa)+o(j_m^2)$. The limiting energy relative to $U_m$, divided by $\delta_m$, is now $(1-R/(8\kappa))(\sin^2\alpha+\sin^2\beta)$. The coefficient is negative, so both angles tend to $\pi/2$ modulo $\pi$ at any sequence of disk minimizers. This proves (4a). The disk condition controls band occupancy; arbitrary two-dimensional bond phases introduce more degrees of freedom.

## A critical point for independent variations of every bond

On every sufficiently large square in this sequence there is a nonuniform field $H_m^*$ stationary under **all** independent bond-phase variations. Its total energy gain relative to the best uniform state is asymptotic to

$$
L^2\bigl(U_m-e(H_m^*)\bigr)\sim
\frac{\sqrt{96}}{2\pi}\left(\frac{R}{8\kappa}-1\right)r^m. \tag{4c}
$$

One can choose $H_m^*$ locally minimizing within the full manifold of $2\times2$-periodic fields, including the two twists. Stationarity in the larger, unrestricted configuration space follows here from the first derivative. The [fixed-neighborhood theorem](fixed-neighborhood.md) subsequently establishes local minimality against every bond variation for the full two-periodic minimizers and controls the long-wavelength transverse Hessian.

To see why all cell parameters are included, near the background write the additional phase on a horizontal bond as $h_y+(-1)^x l_y$ and the one on a vertical bond as $v_x+(-1)^y n_x$, with indices modulo two. The common parts of $h_y$ and $v_x$ are twist directions and their alternating parts give the two amplitudes above. A cell site gauge has three independent differences. On the four coordinates $(l_0,l_1,n_0,n_1)$ its image has dimension three: a gauge in the kernel has zero differences on every edge and is constant. The linear functional $l_0-l_1-n_0+n_1$ vanishes on this image, directly by summing around the cell. The remaining independent direction can thus be chosen as $l_0=-l_1=\theta$, $n_0=n_1=0$. On horizontal bonds this multiplies the hopping by $\exp(i\theta(-1)^{x+y})$. Write $\eta=\sin(2\theta)$. In the block above $X_0\overline{X_1}$ acquires $e^{2i\theta}$ and the squared determinant becomes

$$
4\big[(s_x-d_x)^2+(s_y-d_y)^2+2\eta(s_x-d_x)(s_y-d_y)\big].
$$

The trace coefficient is unchanged. At the background the common band gap is positive uniformly over $s$; hence in a fixed small closed ball around $(d_x,d_y,\eta)=0$ the same band remains completely filled and its root is smooth with bounded derivatives. In the continuum average, changing $s_x\mapsto-s_x$ changes the parameters to $(-d_x,d_y,-\eta)$, and independently changing $s_y\mapsto-s_y$ gives $(d_x,-d_y,-\eta)$. The continuum Hessian at zero is therefore diagonal, with its first two entries equal to $\kappa$. At $d=0$ the bottom eigenvalue is $f(w-8\eta s_xs_y)$, where $w=12+2\cos(2a)+2\cos(2b)$ as before. Its contribution gives the third entry

$$
\tau=16\big\langle s_x^2s_y^2 f''(w)\big\rangle>0.
$$

Here $\langle\cdot\rangle$ denotes the normalized continuum average. The sign follows by differentiating $f(w)=-\sqrt{4+\sqrt w}$. By compactness one may shrink the fixed ball so the continuum Hessian is positive definite uniformly there. The finite-grid Hessian converges to it uniformly over that ball and both twist angles by the uniform continuity of the integrand. Therefore the finite energy too is strongly convex in all three amplitudes throughout this ball for sufficiently large $m$.

The checkerboard derivative at zero is $-2\langle s_xs_y f'(w)\rangle_m$, where the subscript indicates the finite grid. In the two arguments $y_1=2a,y_2=2b$, the function $f'(12+2\cos y_1+2\cos y_2)$ is analytic and has modulus at most one on $|\operatorname{Im}y_i|\le3/2$ because $12-4\cosh(3/2)>2$. Its Fourier coefficients at $(k,l)$ are bounded by $e^{-3(|k|+|l|)/2}$. With the prefactor $\sin a\sin b$, a term survives the grid average only if $2k\pm1$ and $2l\pm1$ are multiples of $m$, so $|k|,|l|\ge p$. Consequently the checkerboard component of the gradient is bounded by $16e^{-3p}=o(|j_m|)$ uniformly in the twists. The first two components have the expansions used for (4a).

For explicit constants, $f''(w)\ge1/(8w^{3/2}\sqrt{4+\sqrt w})$ and $w\le16$ imply $\tau\ge1/(128\sqrt8)>2/1024$, while $\kappa\ge c_0>2/1024$. Shrinking the fixed ball and taking $m$ sufficiently large thus gives the uniform Hessian lower bound $c_3I$ with $c_3=1/1024$. Since $e^{-3}/r<1/2$, the three-component gradient has norm at most $62r^p/p$ by (2a). Every minimizer in this ball, allowing both twists, has amplitude norm at most $62r^p/(p c_3)$; its total gain is at most $(180\cdot62^2/c_3)r^m$. These constants are uniform once the fixed neighborhood and the sufficiently large size condition are in effect.

Strong convexity places the minimizer in the interior uniformly in the twists. The first-order condition with limiting Hessian $\operatorname{diag}(\kappa,\kappa,\tau)$ gives the minimized energy $e(\alpha,\beta,0)-j_m^2(\sin^2\alpha+\sin^2\beta)/(8\kappa)+o(j_m^2)$. Its checkerboard amplitude is $o(|j_m|)$. Minimizing over the compact twist torus gives the asserted $2\times2$ local minimizer and the limit (4c), by (4). All cell phase derivatives vanish there, including the gauge derivatives by invariance.

Finally distribute twists evenly over bonds and let $G$ be the finite group of translations by two sites in each direction. Both the hopping field at the constructed point and its reference bond parameterization are $G$-invariant. For any real phase increments $V$ on the individual bonds, translation invariance and linearity of the first derivative give $De[V]=De[|G|^{-1}\sum_{g\in G}gV]$. The averaged variation is $2\times2$-periodic and hence has zero derivative by the preceding paragraph. This proves unrestricted stationarity. There is also a stationary branch at the explicit twists $(\pi/2,\pi/2)$ with the same leading gain: for odd $m$, reflecting $a\mapsto\pi-a$ sends the grid at $\alpha$ to that at $\pi-\alpha$ and preserves all values $s_x$. The same holds independently for $b$. Thus the twist derivatives at the displayed angles vanish identically, and it suffices to take the unique small-amplitude minimizer there. The two stripe amplitudes at those twists are equal by exchange symmetry.

The finite-group averaging step is an instance of the principle of symmetric criticality. [Palais, *Communications in Mathematical Physics* (1979)](https://link.springer.com/article/10.1007/BF01941322)

## A bound that applies to all bond fields

Twist averaging has a long history in finite electronic systems. Exponential convergence of supercell energies in gapped periodic crystals is known in the reduced Hartree–Fock model. We use a direct finite-matrix argument here because the magnetic fields themselves can vary with $L$ and are optimized over. [Lin, Zong and Ceperley](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.64.016702) · [Gontier and Lahbabi](https://arxiv.org/abs/1507.00316)

Let $F_L$ be the unrestricted minimum per site on the even $L\times L$ torus. Let $B$ be the infimum of quarter-filled infinite-volume energy densities over all periodic bond fields (including all periods), and $U_\infty$ the uniform quarter-flux density. For this statement $B$ can also denote the infimum over any larger infinite-volume class containing the periodic lifts and the uniform field. Then

$$
0\le U_m-F_L\le U_\infty-B+\frac{1-\operatorname{sinc}(\pi/L)}{\sqrt2}
\le U_\infty-B+\frac{\pi^2}{6\sqrt{2}\,L^2},\qquad \operatorname{sinc}(x)=\frac{\sin x}{x}. \tag{5}
$$

To see this, periodically repeat a minimizing $L\times L$ bond field on the plane. In its Bloch fiber of twist $k\in[-\pi,\pi]^2$, distribute the extra phase $k_i/L$ equally over positive bonds in direction $i$. Let $P$ be the original torus occupied projection at $k=0$. The same matrix $P$ in this gauge defines an admissible rank-$L^2/4$ trial projection in every fiber, so the direct integral has the required overall density. Integration over a fundamental twist square suffices, with boundary values irrelevant. Each oriented edge factor has twist mean $\operatorname{sinc}(\pi/L)$, hence $B\le \operatorname{sinc}(\pi/L) F_L$. Bipartite spectral symmetry and $\operatorname{Tr}H^2=4L^2$ give $|F_L|\le1/\sqrt2$ by Cauchy–Schwarz on the lowest $L^2/4$ eigenvalues. Finally $U_m\le U_\infty$ since the uniform bands have a common Fermi gap and $U_\infty$ is the average of the uniform torus energies over twists. These inequalities, and $1-\operatorname{sinc}(x)\le x^2/6$, imply (5). In particular, a finite torus with *total* gain exceeding $\pi^2/(6\sqrt2)$ would already disprove bulk uniform optimality. Assuming $U_\infty=B$ gives an unconditional-in-field $O(L^{-2})$ bound per site, or an $O(1)$ bound on the total gain.

An exponential variant follows under a separate spectral hypothesis. Suppose an unrestricted finite minimizer has occupied-to-empty gap at least $\gamma>0$ at zero additional twist, and $L\ge16\pi/\gamma$. One then has

$$
0\le U_m-F_L\le U_\infty-B+\frac{4000}{\gamma}\exp(-\gamma L/40). \tag{6}
$$

Here $\gamma\le8$ since $\|H\|\le4$. Put $\mu$ halfway across the gap and let $H(k)$ denote the equally distributed twisted matrix. At real $|k_i|\le\pi$ the row-sum estimate gives $\|H(k)-H(0)\|\le4\pi/L\le\gamma/4$. Hence $\mu$ has distance at least $\gamma/4$ from the spectrum for every real twist. Let $a=L\log(1+\gamma/32)$. For $|\operatorname{Im} k_i|\le a$, the largest absolute row and column sums of the additional change are at most $4(e^{a/L}-1)=\gamma/8$, and so is its operator norm. Other real parts reduce by a diagonal unitary gauge to the fundamental square. Take a rectangle with real endpoints $-6,\mu$ and imaginary endpoints $\pm2$. The real-fiber resolvent along its boundary has norm at most $4/\gamma$. The resolvent identity gives a bound $8/\gamma$ for the complex fibers. There is an analytic, $2\pi$-periodic continuation of the energy density

$$
g(k)=\frac{1}{2\pi i L^2}\oint z\,\operatorname{Tr}(z-H(k))^{-1}\,dz .
$$

With contour length at most $28$ and $|z|<7$, it has $|g(k)|\le250/\gamma$ throughout this strip. Shifting the Fourier contours bounds the coefficient at $n\in\mathbb Z^2$ by $(250/\gamma)e^{-a(|n_1|+|n_2|)}$. Writing $v=e^{-a}\le e^{-\gamma L/40}<1/2$, the sum of the nonconstant weights is $4v/(1-v)^2\le16v$. The average of $g$ is an admissible bulk energy, and $g(0)=F_L$. This proves (6). Both the value of $B$ and the existence of a size-independent $\gamma$ for unrestricted minimizers remain undetermined here. Formula (6) does not bound distances between configurations.

The numerical diagnostic evaluates (3) by two mesh sizes, giving $\kappa\simeq0.052538890180$ and $R/(8\kappa)-1\simeq2.710093601882$. It separately optimizes one and two simultaneous amplitudes at the limiting best twists at seven sizes up to $L=126$, with two decimal precisions. At the symmetric twists it also solves both independent stationarity equations with the checkerboard amplitude included for $L=6,10,14$. The five Lean lemmas check the one- and two-direction band separators, the discriminant identity and the nonnegative square remainder in the curvature calculation over ordered rings. The quadrature, spectral perturbation and uniform asymptotics are justified by the arguments above. [Diagnostic](../tools/check_quarter_gap.py) · [Numerical output](../verification/quarter-gap.txt) · [Lean source](../lean/QuarterGap.lean) · [Lean verification record](../verification/QuarterGap.txt)

## Numerical search for bulk competitors

Three early screens tested whether the bulk term in (5) could be positive. Its vanishing follows from the [all-period supporting inequality](global-sos.md). These are finite floating-point searches. They do not enter the proofs. All filling fractions refer to the fraction of occupied single-particle orbitals. [Source code](../tools/screen_quarter_bulk.py) · [Complete output](../verification/quarter-bulk-screen.txt)

1. **Macroscopic phase separation.** Compute the normalized cumulative sum of the Harper eigenvalues for each coprime uniform flux $2\pi p/q$, $0\le p/q\le1/2$, $q\le19$, on an $18\times18$ twist mesh. For each sampled density $\rho\ne1/4$ calculate $(e(\rho)-U_\infty^{\rm mesh})/(\rho-1/4)$. A common supporting slope excludes an improving mixture of these sampled phases and densities. The largest slope on the left was $-1.798240415$ at $4/17$, and the smallest on the right was $-1.718995605$ at $5/19$. Among the other fluxes the smallest same-density excess was $0.010471363$, at flux fraction $4/17$. The historical uniform-flux energy calculations also compare a commensurate field with uniform alternatives. [Hasegawa, Hatsugai, Kohmoto, and Montambaux](https://doi.org/10.1103/PhysRevB.41.9174)
2. **Opposite-flux domains.** For a periodic pattern of $a$ columns with $+\pi/2$ followed by $a$ columns with $-\pi/2$, sum the lowest quarter of the full pooled spectrum on a $32\times32$ twist mesh. Positive costs were found at the 13 tested widths between 1 and 20. The energy-density cost times $a$ was $0.048445504$ at $a=20$. These samples permit occupied states to redistribute between all Bloch sectors.
3. **Transverse Hessian.** In the four-column Landau gauge the vertical-current matrix element between $k$ and $k+Q$ has diagonal entries $-2\sin(k_y+Q_y/2+\pi x/2)$ up to a common phase. The code adds the occupied expectation of minus the vertical hopping to one quarter of the Brillouin-zone average of the occupied-to-empty second-order sums, over the two transfers $\pm Q$ with denominator $E_0(k)-E_b(k\pm Q)$. This normalization gives the quadratic response $K_{yy}(Q)$ to a vertical phase of unit mean-square amplitude. Its plaquette-flux counterpart is $K_{yy}(Q)/[4\sin^2(Q_x/2)]$. On both $40^2$ and $56^2$ electron-momentum meshes, the minimum across the $16\times17$ nonzero probe grid was approximately $0.00748289$ at $(\pi,\pi)$. The $56^2$ mesh gave $K_{yy}(0,0)=-4.7\times10^{-15}$ and $K_{yy}(\pi,0)=0.2101555607$, agreeing with gauge invariance and the independent identity $K_{yy}(\pi,0)=4\kappa$. Tan and Thouless previously analyzed such a nonuniform response at half filling. [Tan and Thouless](https://doi.org/10.1103/PhysRevB.46.2985)

From the repository root, `python -B tools/screen_quarter_bulk.py` reproduces these screens using NumPy. A local CPython 3.10 run took approximately ten seconds.
