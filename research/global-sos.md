# Optimal flux at quarter filling on large square tori

## Statement

The seven-step certificate below proves the bound used in the finite-size estimates. The [eight-step argument](quarter-ratio.md) retains this spectral reduction and improves the all-period conclusion to $0.0011\le\gamma_4<0.003609122$. All finite-size thresholds below continue to use the weaker bound.

Let $H$ have unit-modulus nearest-neighbor hopping, arbitrary phases, conjugate reverse hopping and no other entries on an even $L\times L$ periodic square. Put $V=L^2$. Let $E(A)$ be the **total** of its lowest $V/4$ eigenvalues. Write $E_*$ for its unrestricted minimum, $E_U$ for the minimum over constant plaquette flux $\pm\pi/2$ with both twists free, and $E_2$ for the minimum over fields admitting a two-periodic bond gauge with free twists. Let $\eta$ minimize the largest angular bond discrepancy from the uniform family over site gauges, twists and both orientations.

**Theorem.** For every even $L\ge512$, $E_*=E_2$ and **every** minimizer admits a two-periodic bond gauge.

* If $4\mid L$, then $E_*=E_U$. Every minimizer has uniform plaquette flux of one of the two orientations.
* If $L=2m$ with $m$ odd, put $r=5-\sqrt{24}$ and $p=(m-1)/2$. For every field and every minimizer $A_*$, respectively,
$$
 E(A)\ge E_U-540000\,r^m,\qquad \eta(A_*)\le 3000\,r^p/p . \tag{1}
$$
The unrestricted gain satisfies
$$
 \lim_{\substack{m\to\infty\\m\ {\rm odd}}}
 \frac{E_U(2m)-E_*(2m)}{r^m}
 =\frac{\sqrt{96}}{2\pi}\left(\frac{2\sqrt6/\pi}{8\kappa}-1\right)>0 ,
 \tag{2}
$$
where $\kappa$ is the continuum curvature in the [band calculation](quarter-gap-bounds.md). The right hand side is about $4.23$, so the minimizing field is nonuniform for all sufficiently large odd $m$. Section 6 determines the exact twists and counts the minimizing gauge classes.

For the bulk result define
$$
 G=\langle\cos^2\Phi_a\rangle,\qquad
 h=\langle1+\cos(\Phi_a+\Phi_b)\rangle,\qquad d=G+h .
$$
Site or face averages are uniform, and the last pair average uses both axes with equal weights and all translates. Put $f_\mu(t)=\min(t-\mu,0)$. There is a single $\mu_0\in[-1.7558800,-1.7558798]$ such that every periodic pattern of plaquette angles on the plane satisfies
$$
 \Delta=\tau f_{\mu_0}(H_A)-\tau f_{\mu_0}(H_U)\ \ge\ (G+h)/2000. \tag{3}
$$
Here $\tau$ denotes spatially averaged diagonal and $U$ denotes either uniform orientation. The identity of the two reference values follows by conjugation. Periodic plaquettes can have arbitrary real mean, even when the bonds have no periodic gauge. In the periodic class equality of grand energies requires one uniform orientation. At quarter filling the same inequality holds for the energy density difference by the variational principle. In particular the earlier [checkerboard upper bound](finite-test.md) gives $0.0005\le\gamma_4<0.0037414440$.

Sections 1-3 prove (3) by spectral interpolation, a long-walk bound and an exact Gram decomposition. Section 4 uses the bulk margin to obtain a strictly convex neighborhood containing every finite minimizer.

## 1. Spectral comparison

Define $K=H^2-4I$, $T$ the sum of the four straight length-four transports, $D=12I+T$, $R=K^2-D$, $U_0=(K-4I)/8$ and $V_0=T/4$. Use $a=-\mu_0$. For $q\in[-4,12]$, $z\in[8,16]$ let
$$
 t=\sqrt z,\quad s=\sqrt{4+t},\quad S=(s-a)/4,\quad
 c=1/(16ts),\quad b=(c-S/(2z))/t,\quad \ell=2tc-3zb .
$$
Let $g(q)=(\sqrt{4+q}-a)_+/2$ and
$$
 P_z(q)=(q+t)^2[c+b(q-2t)]=S+c(q^2-z)+bq^3+\ell q .
$$
For $u=(q-4)/8,\ v=(z-12)/4$ put
$$
 p(u,v)=32.55+78.02u-116.76u^2+55.43u^3-40.44v+38.10v^2.
$$
Throughout the slope interval,
$$
 g(q)\le P_z(q)+10^{-6}p(u,v)(q^2-z)^2 . \tag{4}
$$
Here is the exact finite check. Substitute $q=y^2-4$, $t=s^2-4$, $z=t^2$. On the zero branch divide by $(q+t)^2$ and multiply by $16st^3$. On the active branch divide by $(q-t)^2$ and multiply by $16st^3(y+s)^2$. With $\lambda=10^{-6}p$, the expressions to certify are
$$
 t^2+(t-2s(s-a))(q-2t)+16st^3\lambda(q-t)^2,
$$
$$
 (y+s)^2[t^2+(t-2s(s-a))(q+2t)+16st^3\lambda(q+t)^2]+4t^3.
$$
The active calculation subtracts the tangent of $(y-a)/2$ at $q=t$. Removable contacts follow by continuity. On $2.613\le s\le2.8285$ and $y\in[0,1.8]$ or $[1.7,4]$ respectively, the [Bernstein routine](../tools/verify_short_polynomial.py) verifies positivity at both slope endpoints by integer subdivision to depth at most five. Affinity in $a$ gives the full interval.

Bipartite symmetry gives $-\tau f_{\mu_0}(H)=\tau g(K)$. In finite volume pair the spectra of $K,D$ with weights $|\langle v_q,w_z\rangle|^2/V$ in orthonormal bases. The matrix element of $R$ between these vectors is $(q^2-z)\langle v_q,w_z\rangle$. Thus (4) integrates to
$$
 -\tau f_{\mu_0}(H)\le
 \mathcal C+10^{-6}\mathcal R,\quad
 \mathcal C=\tau[S(D)+c(D)R+b(D)K^3+\ell(D)K],
$$
$$
 \mathcal R=\tau[(32.55+78.02U_0-116.76U_0^2+55.43U_0^3)R^2]
 -40.44\tau V_0R^2+38.10\tau V_0^2R^2 .
$$
Only one-variable powers occur in this particular $p$. No commutation of $K,D$ has been used. Plane traces follow by increasing even repetitions for periodic bond fields. For general periodic plaquettes shift the mean to a sequence of rational multiples of $2\pi$. Each shifted pattern admits periodic bonds after cell enlargement. Closed-walk averages are continuous in the angles and continuous spectral functions are uniformly approximable by polynomials.

At uniform quarter flux $R=0$ by the four-step path identity, also obtained by setting the flux to $\pi/2$ in the [squared residual formula](ten-step.md). The coarse shifts commute and $\mathcal C=\bar S$, the mean of $S(12+2\cos x+2\cos y)$ over both angles. The trace of the $K$ and $K^3=DK$ terms vanishes by displacement on the plane. The uniform lower band is separated from the others by a gap containing $\mu_0$ and has density $1/4$, by the [four-site spectrum](quarter-gap-bounds.md). Thus $U_\infty=\mu_0/4-\bar S$ is its bulk energy density.

## 2. A strip estimate for the long transports

Let $C=\langle\cos\Phi_a\rangle$. For four consecutive collinear faces let
$$
 t_I=\langle\cos(\Phi_1+\Phi_2+\Phi_3)+\cos\Phi_1+\cos\Phi_2+\cos\Phi_3\rangle,
 \qquad \delta=1-\langle\cos(\Phi_1+\Phi_2+\Phi_3+\Phi_4)\rangle .
$$
Here $|t_I|\le2h$ by the identity $4\cos((A+B)/2)\cos((B+C)/2)\cos((A+C)/2)$ and Cauchy–Schwarz. We prove on the plane
$$
 10^6(\bar S-\mathcal C)\ge18300h+1920(2h-t_I). \tag{5}
$$

Write $F(12+x)=\sum F_n x^n$ for $F=S,c,b,\ell$. Let $r_n=\binom{n}{n/2}^2$ for even $n$, zero otherwise. Put $\bar F=\sum r_nF_n$ and $b_*=\sum_{n\ {\rm odd}}r_{n+1}b_n/4$. Choose $a$ by
$$
 8\bar c+48\bar b-16b_*=0 .
$$
This affine equation has a unique root in the stated interval, with opposite signs certified at its two endpoints. This definition removes the linear response directly. It identifies the same chemical potential used in the [bulk reduction](grand-reduction.md). Indeed for a constant change $\Phi=\pi/2+\epsilon$, $h=O(\epsilon^2)$ and $M=O(\epsilon^2)$ by the four-step identity. The scalar difference $g(q)-P_z(q)$ divided by $(q^2-z)^2$ is bounded in absolute value on the compact spectral rectangle, with removable contacts at $\pm\sqrt z$ away from the kink. The paired trace error is therefore $O(M)$. The expansion below, with absolute values on all the nonlinear terms, gives slope $8\bar c+48\bar b-16b_*$ for the grand potential because $C=-\sin\epsilon$. Thus the affine root is exactly the stationary choice.

The only displacement of $R$ in $4\mathbb Z^2$ is zero. Its diagonal is twice the sum of the four incident cosines, of mean $8C$. The diagonal of $K^3$ has a single-face part with weight eight on each incident face and two on each of the eight outer faces across their exterior edges. The remaining part is a nonnegative sum of domino penalties of mean $24h$. These follow by expanding $H^6-12H^4+48H^2-64I$ as in the [walk enumeration](../tools/verify_coarse_trace.py). The single-face parts have root mean squares at most $8\sqrt{h/2}$ and $48\sqrt{h/2}$ by pairing adjacent faces and using $|(\cos A+\cos B)/2|\le|\cos((A+B)/2)|$. All estimates include the average over the rotations of a walk.

The other relevant entries of $K^3$ are the four axial shifts by four. Divide each by its straight transport to get $B_e$. This is 4 plus the products over each nonempty consecutive interval of the four unit face phases on either side, with opposite conjugations on the two sides. The real mean is exactly
$$
 \langle\Re B_e\rangle=-4C+6h+4t_I-2\delta .
$$
The multiplicities for lengths one through four are $8,6,4,2$. As in the [short comparison, §2](short-comparison.md), $\|B_e\|_2\le13\sqrt{2h}$. Indeed with $w_j=z_jz_{j+1}$, each side's even terms including 2 sum to $(1+w_2)+(1+w_1)(1+w_3)$, costing three units of $\sqrt{2h}$. The odd terms sum to $z_2+z_3+(z_1+z_4)(1+w_2)$. The last products cost four units across both sides. The real and imaginary parts of the two middle pairs each cost two units, using the cross-segment pairs for the imaginary part. The total is $10+2\sqrt2<13$ units.

For a closed coarse walk let $A$ be its absolute winding area in coarse squares, counting multiplicity. Each coarse square splits into **four straight strips of length four**. Hence its walk holonomy $Z$ satisfies
$$
 \|Z-1\|_2\le4A\sqrt{2\delta},\qquad
 \langle1-\Re Z\rangle\le16 A^2\delta.
$$
Use the same estimate for a coarse walk closed by the straight segment in the marked $B_e$ term. One may rotate the strip tiling with every rotated copy of the walk. Each segment then samples both axes. Relative to the zero-curvature replacement the costs per walk are at most $16 A^2\delta$ for $S$, $4A(8|c_n|+48|b_n|)\sqrt{h\delta}$ for the weighted single-face terms, and $104 A |b_{n-1}|\sqrt{h\delta}$ for the marked term of total length $n$. The first cost is multiplied by $|S_n|$.

For the nonnegative domino part keep the exact terms of orders zero and two, and use absolute values thereafter. Write $A_{n,j}$ for the sum of $A^j$ over coarse returns of length $n$. Marking the last step counts precisely the $r_n$ returns in the shifted term. There is no contribution from $\ell(D)K$ by displacement. After cancellation of $C$ the lower bound for $\bar S-\mathcal C$ is
$$
 B h+16b_*(2h-t_I)+8b_*\delta - F\delta - N\sqrt{h\delta},
$$
where
$$
 \begin{aligned}
 B&=-24(b_0+4b_2+\sum_{n\ge4,\ {\rm even}}r_n|b_n|)-56b_*,\\
 F&=\sum_{n\ge4,\ {\rm even}}16A_{n,2}|S_n|,\\
 N&=\sum_{n\ge4,\ {\rm even}} A_{n,1}(32|c_n|+192|b_n|+104|b_{n-1}|).
 \end{aligned}
$$
In units of one millionth the [rational checker](../tools/verify_global_sos.py) gives $B\ge18900$, $b_*\ge120$, $F\le57$, $N\le1266$. It counts both area moments through length ten and uses $A\le n^2/16$ thereafter. On the circle of radius 11 around 12, $|S|,|b|,|c|<2$. Cauchy's estimate and $r_n\le4^n$ bound each omitted weighted summand from even order 42 by $20000 n^4(4/11)^n$, with successive ratio below $1/2$. The tail of the slope or $b_*$ is below $1000(4/11)^{41}$. Endpoint checks suffice by affinity and convexity of absolute values. Finally $600h+903\delta\ge1266\sqrt{h\delta}$, which proves (5).

## 3. A positive decomposition using seven-step open paths

Let $M=\tau R^2$ and $X$ be the mean squared mass of each column of $R$ at Manhattan distance four, summed there before averaging over columns. This $X$ includes both $(2,2)$ and $(3,1)$ and their symmetry images. The four straight entries cancel. One has
$$
 \tau V_0^2 R^2\le M/4+X/8 . \tag{6}
$$
Indeed $T^2$ has four returns, and among displacements within a residual column the only other possible connections are by $(\pm4,\pm4)$. Both endpoints then have distance four, and each such endpoint has at most one partner. Each connection has at most two paths. The row-sum bound on this outer shell proves (6). Write $\mathcal R_+$ for $\mathcal R$ with this substitution. Crucially the signed correlation $\tau TR^2$ is retained exactly.

The central finite identity is
$$
 \mathcal F=18300h+1920(2h-t_I)-500(G+h)-\mathcal R_+
 =\frac{1}{5120000000}\sum_{\nu=1}^9
  \left\langle b_\nu^* A_\nu b_\nu\right\rangle_{\rm sym}\ge0 . \tag{7}
$$
The average includes translations and the eight symmetries of the square. The integer matrices $A_\nu$ are given by their lower triangles in [global-gram.json](../verification/global-gram.json). Their dimensions are $118,103,79,63,55,33,29,19,5$. The vectors $b_\nu$ consist of differences or sums of characters of the face phases. The construction below specifies every entry and both exact checks of (7).

1. Take all seven-step paths from the origin to an endpoint $(i,j)$ with $0\le j\le i<7$, $i+j\le7$ and $i+j$ odd, in increasing lexicographic order of endpoints. Within an endpoint sort paths lexicographically from the **last** step, with directions east, west, north, south. In axial gauge horizontal steps have phase one. A vertical step contributes the signed row between columns 0 and its abscissa, with sign reversed for a downward step or a negative abscissa. Write $k$ for the resulting integer face exponents. Keep each distinct $k$ once, in first-occurrence order.
2. Let $\chi_k=\prod z_x^{k_x}$ with $z_x=e^{i\Phi_x}$, and $s_k=\sum_x k_x$. In each of the two parities of $s_k$ choose the first exponent $p$ as representative. For every other exponent, in the original order, form $\chi_k-i^{s_k-s_p}\chi_p$, where $i$ in the power is the imaginary unit. The sign is real. Each resulting entry vanishes at both uniform orientations. These are the entries of $b_\nu$.
3. On expansion, pair conjugates, so a product of two characters contributes the cosine of their exponent difference. Classify the difference up to sign, translation and the square symmetries. These equivalences hold after the indicated average, including for orientation-reversing reflections. The two sides of (7) agree exactly in all 468 classes, including the constant. No bound on the spatial period is used.
4. For positive definiteness, the first checker takes a positive leading pivot $a$ with remaining column $v$ and replaces its trailing $n\times n$ block $B$ by $B-\lfloor vv^\top/a\rfloor-nI$ entrywise. This matrix lies below the Schur complement in quadratic-form order because the symmetric rounding error has absolute row sums at most $n$. Induction from the last pivot proves positive definiteness. The second checker constructs an integer lower triangular matrix $L$ per block and checks that $10^{16} A_\nu-LL^\top$ has positive strictly dominant diagonal.

For clarity, the [first checker](../tools/verify_global_sos.py) reconstructs the left side using
$$
 \tau K^j R^2=\tau[K^{j+4}-24K^{j+2}+148K^j-2K^{j+2}T+24K^jT],
 \qquad 0\le j\le3 ,
$$
$$
 \tau TR^2=\tau[K^4T-24K^2T-8K^2+96I].
$$
Here $T^2$ contributes only its four returns against a power of $K$ of range at most six. The trace of $T^3$ vanishes. These equations use cyclicity of trace. They are not identities of operators. The [second checker](../tools/audit_global_sos.py) instead builds the open columns $R$, $Y=(H^2-8I)R$ and $HY$ in the opposite axial gauge, with vertical links one. For example $512\tau U_0^3R^2=\tau[(HY)^*HY-8Y^*Y]$. It constructs $TR$ directly, enumerates the character list from all words, and uses its own reduction of winding classes. Both checks use only Python integers and rational arithmetic. [First record](../verification/global-sos.txt) · [Second record](../verification/global-audit.txt)

The [construction program](../tools/build_global_sos.py) searches for Gram matrices by alternating reflected projections onto the positive cone and the affine coefficient constraints, with the two uniform vectors projected out. It rounds a reduced matrix in each block and eliminates the residual coefficient error over the rationals. Floating-point search is unnecessary for verification. The positive matrices and the exact polynomial identity are the certificate.

Combining (4)–(7) gives $10^6\Delta\ge500d$, proving (3). When $d=0$, all face phases are $\pm i$ by $G=0$, and $h=0$ forces the same sign on every edge. This proves the periodic equality statement. For arbitrary nonperiodic fields the minimum thermodynamic energy density on growing square boxes at quarter filling is also $U_\infty$. Indeed close the box periodically, with a change of order its perimeter in the energy by the trace norm of the boundary bonds. Apply the finite estimate below and use the uniform comparison for the matching upper bound. For odd sides add or remove one row and column and change the particle number by $O(L)$ at cost at most four per level. This density argument does not classify nonperiodic fields with a zero density of defects.

## 4. From the plane to all large finite minimizers

Let $\xi_L=10^5(4/11)^{\lceil(L-6)/4\rceil}$. On every even torus of side $L\ge 26$,
$$
 E(A)-E_U\ge V(d/2000-\xi_L). \tag{8}
$$
Indeed (4) holds directly on the torus. All traces in $\mathcal R$ have length at most 16, so they equal the corresponding plane averages on the periodic lift. In $\mathcal C$ every term of order $n$ in the $T$ series has length at most $4n+6$. Terms of length below $L$ have identical traces per site. For the two tails use the preceding Cauchy bounds, $|\ell|<160$ on that circle, $\|R\|\le160$, $\|K\|\le12$ and $\|T\|\le4$. The total discrepancy is below $\xi_L$ since $2(2+320+2\cdot12^3+160\cdot12)/(1-4/11)<10^5$. Finally $E(A)/V\ge\mu_0/4+\tau_{\rm torus} f_{\mu_0}(H_A)$ by the variational principle and $E_U/V\le U_\infty$ by averaging the two uniform twists. The latter averaging preserves the rank because of the uniform band gap.

Take $L\ge512$ even. For **any** field with $E(A)\le E_U$, define $b_L=2L\sqrt{2000\xi_L}$. Each face has $|\cos\Phi_a|\le b_L/2$ and is within $b_L$ of some signed quarter flux. Each adjacent penalty is at most $4000V\xi_L=b_L^2/2$, excluding opposite signs. Moreover
$$
 4L b_L\le 10^{-8} L^{-2},\qquad
 10^{12} L^4\,2^{-\lceil(L-2)/4\rceil}<10^{-3}. \tag{9}
$$
These follow by rational checks at $512,513,514,515$ and the decreasing four-step ratios. After conjugation write the plaquettes as $\pi/2+F_a$ with $|F_a|\le b_L$. Since $\sum F_a$ is a multiple of $2\pi$ and $Vb_L<1$, it vanishes exactly. Subtract the mean of each horizontal row, integrate the remainder horizontally into the vertical bonds and integrate the row means vertically into the horizontal bonds with the opposite sign. The largest increment is at most $2L b_L$. The remaining flat connection is a gauge and two twists. Absorb the mean increments into these twists. This gives an additive bond vector $a$ of zero mean in each direction with $\|a\|_\infty\le4L b_L$ about a uniform representative.

### Strict transverse convexity

Use unnormalized Euclidean norms on positive bonds. A mean-zero real increment $v$ orthogonal to lattice gradients satisfies
$$
 \|\operatorname{curl}v\|_2^2\ge4\sin^2(\pi/L)\|v\|_2^2\ge16L^{-2}\|v\|_2^2
$$
by the Fourier symbol of the difference operator. Along $sv$ at any uniform representative, (3) implies that the lifted grand Hessian in total units is at least $0.001\|\operatorname{curl}v\|_2^2$. This follows by expanding $G$ to second order, dropping $h\ge0$ and taking the symmetric second difference.

Here is an explicit comparison with the finite canonical Hessian at that representative. Put $W=K^2-12I$. At the uniform field $\|W\|\le4$. For $|z|\|v\|_\infty\le1/8192$ continue the two directions of each bond with opposite exponents. The operator changes by at most $8/8192$ in norm by row and column sums. Telescoping gives $\|W(z)\|\le5$, since $(4\cdot5^3+16\cdot5)8/8192<1$. For real perturbations here the gap stays open. By bipartite symmetry the grand energy per site equals the trace per site of
$$
 -\tfrac14(\sqrt{4+\sqrt{12+W}}+\mu_0)\,[I+K/\sqrt{12+W}].
$$
Indeed the second factor selects $K>0$ with weight two. The negative half of these levels lies below $\mu_0$ and the other branch is separated. The expression gives the analytic continuation of the real trace. Expanding in $W$ on radius 10 gives coefficients of $I,K$ bounded by $2\cdot10^{-n}$, hence norm at most $60\cdot 2^{-n}$ per term. Orders $4n+2<L$ coincide on both systems. Cauchy's second-derivative bound on the difference of the tails gives an error at most
$$
 10^{12}V\,2^{-\lceil(L-2)/4\rceil}\|v\|_\infty^2 .
$$
This uses $480\cdot8192^2<10^{12}$. The finite rank is constant and equal to $V/4$, so the grand and canonical Hessians agree there.

Throughout $\|a\|_\infty\le 10^{-8}L^{-2}$ the total Hessian changes by at most $3000\|a\|_\infty\|v\|_2^2$. To see this use the occupied contour with real endpoints $-6,-2$ and imaginary endpoints $\pm1$, of length 12. The resolvents have norm at most four and differ by at most $64\|a\|_\infty$, since the uniform distance to the contour is at least $1/2$. Thus the projection difference costs at most $128\|a\|_\infty$. The second bond derivative has trace norm at most $2\|v\|_2^2$, and its change costs another factor $\|a\|_\infty$. In the contour response trace with two first derivatives and two resolvents, each first derivative has Hilbert–Schmidt norm $\sqrt2\|v\|_2$ and its change costs the same extra factor. Telescoping bounds the coefficient by $258+(12/(2\pi))\,2(2\cdot16+2\cdot256)<3000$.

It follows from (9) that the finite Hessian is strictly positive on this transverse space in the entire tube. Gauge gradients and all their mixed terms vanish identically. Average $a$ over translations by two sites in both directions, calling the result $\bar a$. The uniform representative can be chosen two-periodic with distributed twists by the [explicit gauge](quarter-gap-bounds.md). On the segment from $\bar a$ to $a$ the derivative at the start vanishes by invariance under these translations. The segment stays in the tube. Integrating the Hessian proves that averaging lowers energy strictly unless $a-\bar a$ is a gradient. Hence $E_*=E_2$ and every minimizer is gauge-two-periodic.

If $4\mid L$, translating a uniform representative by a single step changes a transverse cycle by phase $\exp(\pm i L\pi/2)=1$. Its translate is gauge-equivalent to itself, even with the twists fixed. The same averaging works over **all** translations. The mean-zero vector then averages to zero. This proves $E_*=E_U$ and classifies the plaquettes of every minimizer on this subsequence.

## 5. Exponential rate and explicit constants

Let $L=2m\ge512$ with $m$ odd, $p=(m-1)/2\ge128$, $t_m=r^p/p$. After translation averaging, take the orthogonal complement of gradients on the two-periodic cell. In units of squared norm per site use coordinates $(x,y,z)$ with horizontal increment $x(-1)^j+z(-1)^{i+j}/\sqrt2$ and vertical increment $y(-1)^i-z(-1)^{i+j}/\sqrt2$ at site $(i,j)$. These three modes are orthogonal, span the transverse mean-zero space and have squared curl multipliers $4,4,8$. The orthogonal projection does not increase the Euclidean norm. Its largest bond entry is at most twice the original maximum. In fact $x,y$ are signed means on four bonds each, and $z/\sqrt2$ is a signed mean on all eight bonds. Use the preceding contour bound on the doubled tube $\|a\|_\infty\le2\cdot10^{-8}L^{-2}$, where its proof is unchanged. On the straight segment from zero to the resulting vector, the per-site Hessian in these three coordinates is bounded below by $0.003I$ by the estimates in §4. In particular the finite tail in the Hessian costs at most $0.001/L^2$ per squared bond norm and the doubled tube costs at most $0.00006/L^2$.

We record the uniform-in-twist current bound in these coordinates,
$$
 |\partial_x e(0)|,\ |\partial_y e(0)|\le2t_m,\qquad
 |\partial_z e(0)|\le t_m,\qquad e=E/V. \tag{10}
$$
For the first two entries use the [Fourier cut formula](even-square-flux.md) for $H_1(w)=2(1+2/\sqrt{w})/\sqrt{4+\sqrt w}$. The derivative of a lowest band eigenvalue in one of the two directions is $\sin t\,H_1(12+2\cos u+2\cos(2t))$ up to sign, with the other grid doubled. The normalized energy has weight $1/4$. Write $\bar c_k$ for its $H_1$ Fourier coefficients averaged on the horizontal grid as in that formula. The grid selection rule gives a bound of $\tfrac14\sum_{b\ge1,\ b\ {\rm odd}}(|\bar c_{(bm-1)/2}|+|\bar c_{(bm+1)/2}|)$.

Here are sufficient constants for that sum. Put $R(x)=(x-\sqrt{x^2-4})/2$. On the cut the density $-\Im H_1(-s+i0)$ is nonnegative. For $0<s<1$ it is at most $3/\sqrt{s}$ and the cut denominator is at least 9. If $v$ is the angular distance of $u$ from $\pi$, the kernel is at most $r^k\exp[-k(s+4v^2/\pi^2)/15]$. This follows from $(\log R)'=-1/\sqrt{x^2-4}$ on $10\le x\le15$. At $k=p,p+1$ the mean of the angular Gaussian is bounded by $2/m+\sqrt{15\pi}/(4\sqrt k)<4/\sqrt k$, by comparison on the two monotone halves with their integrals. Thus the small-$s$ part costs at most $4\sqrt{15\pi}r^k/(3\pi k)<3r^k/k$. The remaining integral is bounded by $2R(11)^{k-1}$ by keeping one kernel factor and using $|c_1|\le2$. Since $R(11)>1/11$ and $R(11)/r<11/12$, this is at most $r^k/k$ for $k\ge128$. At larger odd windings use $|\bar c_k|\le 2r^{k-1}$, from the same positive density. Their summed contribution is at most $6r^{p+m}$. This proves the two bounds using $1/10<r<11/100$.

The checkerboard mode is gauge-equivalent to a horizontal checkerboard of amplitude $\sqrt2 z$. With $f(w)=-\sqrt{4+\sqrt w}$ the derivative per site with respect to the sine of twice this amplitude at zero is, up to sign, $-2\langle\sin a\sin b\,f'(12+2\cos(2a)+2\cos(2b))\rangle_m$ by the [four-site determinant](quarter-gap-bounds.md). In the doubled variables $f'$ has modulus below one on the complex strip of half-width $3/2$ in each variable, since $12-4\cosh(3/2)>2$. Each surviving Fourier index in both directions has magnitude at least $p$. Summing the geometric tails gives a bound $16e^{-3p}$ before the chain rule. After multiplication by $2\sqrt2$ this is at most $t_m$ because $e^{-3}/r<1/2$ and $46p\le2^p$. This proves (10).

At a global minimizer the three derivatives vanish with the twists fixed. Strong convexity and (10) bound its coordinate norm by $3t_m/0.003=1000t_m$. The largest angular bond change is at most $3000t_m$. The per-site energy drop from zero amplitudes at those twists is at most $9t_m^2/(2\cdot0.003)=1500t_m^2$. The best uniform energy can only decrease this drop. Multiply by $4m^2$ and use $m/p\le3$ and $1/r<10$ to obtain (1).

For (2), the uniform-in-twist small-amplitude expansion in [the band calculation, (4)–(4c)](quarter-gap-bounds.md) applies to every global minimizer by (1). In its notation, the uniform penalty per site is $\delta_m(\sin^2\alpha+\sin^2\beta)+o(\delta_m)$, the two leading derivatives in the sine coordinates are $j_m(\sin\alpha,\sin\beta)/2+o(|j_m|)$, and the checkerboard derivative is $o(|j_m|)$. The limiting Hessian is diagonal with entries $\kappa,\kappa,\tau_{\rm cb}>0$. Minimizing the quadratic terms gives a gain per site of $2(R_0/(8\kappa)-1+o(1))\delta_m$, where $R_0=2\sqrt6/\pi=\lim j_m^2/\delta_m$. Here $\kappa\le1/8$ and $R_0>1$. Both twists approach $\pi/2$ modulo $\pi$ in the stated background gauge. Finally $\delta_m\sim\sqrt{96}\,r^m/(16\pi m^2)$ gives (2).

## 6. Exact optimal twists and the number of minimizing gauge classes

Use the background of the [two-direction band calculation](quarter-gap-bounds.md). At zero twist the positive horizontal bond at $(i,j)$ is $(-1)^{ij}$ and the vertical one is $\exp(\mathrm i\pi(i\bmod 2)/2)$. Add $\alpha/L+x(-1)^j+\theta(-1)^{i+j}$ horizontally and $\beta/L+y(-1)^i$ vertically to their phases. These are background twists, before adding the modulations. Each twist is taken modulo $2\pi$. In this section use $D'=(d_x,d_y,\zeta)=(\sin 2x,\sin 2y,\sin 2\theta)$ with the inverse sine near zero. In particular $\theta=\sqrt2 z$ after the checkerboard gauge change in §5. The negative orientation follows by complex conjugation.

**Corollary.** For $L=4n\ge512$, the minimizing uniform twists are precisely $\cos\alpha=\cos\beta=(-1)^{n+1}$. There is one minimizing gauge class per orientation. For all sufficiently large $L=2m$ with $m$ odd, the minimizing twists satisfy exactly
$$
 (\alpha,\beta)\in\{\pi/2,3\pi/2\}^2 .
$$
There is one minimizing gauge class per twist pair per orientation. The four classes at a given orientation are translates. At $(\pi/2,\pi/2)$ the two stripe amplitudes are equal. These statements classify the minimizers up to gauge, translation and conjugation. We do not assign the explicit threshold 512 to the odd-$m$ twist conclusion.

For $L=4n$ the two-periodic cell gives the uniform energy as one quarter of the grid mean of $f(12+2\cos(2a)+2\cos(2b))$, with $a=(2\pi i+\alpha)/m$ and $b=(2\pi j+\beta)/m$. Now $m=2n$, so the doubled angles run twice through the respective $n$-point grids with shifts $\alpha,\beta$. The [divided-difference formula](even-square-flux.md) gives derivative sign $(-1)^n$ with respect to each of $2\cos\alpha,2\cos\beta$ separately, since $(-1)^nf^{(n)}>0$. This proves the first assertion by §4.

For odd $m$, let $e_m$ denote the per-site energy in the displayed coordinates and put $U_m=E_U/L^2$. With the signed current $j_m$ and penalty $\delta_m$ of §5, define
$$
 F_m(\alpha,\beta,u)=\frac{e_m(\alpha,\beta,j_m u)-U_m}{\delta_m},
 \qquad u\in\mathbb R^3.
$$
Here the third argument of $e_m$ is the whole vector $D'$. On every fixed bounded $u$ ball, convergence holds with all derivatives of order at most two in the five variables,
$$
 F_m\longrightarrow
 F=\sin^2\alpha+\sin^2\beta+
 \frac{R_0}{2}\big[u_1\sin\alpha+u_2\sin\beta+
 \kappa(u_1^2+u_2^2)+\tau_{\rm cb}u_3^2\big]. \tag{11}
$$

We justify the derivative assertion separately because uniform convergence of energies alone would not give exact angles. Expand the zero-amplitude band function in the doubled angles $2a,2b$. Its coefficients, and those of $H_1$ and $f'$ used in §5, are bounded by $C\exp[-3(|k|+|l|)/2]$ by the same analytic strip. The uniform energy selects indices $(hm,km)$ with twist factors $\exp(2\mathrm i(h\alpha+k\beta))$. Apart from the constant and the four first axial indices, their sum is $O(e^{-3m})$ in $C^2$, since two derivatives cost at most $4(|h|+|k|)^2$. Exchange symmetry and the definition of $\delta_m$ therefore give the first two terms in (11) with $o(1)$ error in $C^2$, as $e^{-3m}=o(\delta_m)$.

For the $d_x$ derivative the sine prefactor selects $2k\pm1=hm$, $2l=2jm$ with $h$ odd. Except for $|h|=1,j=0$, the sum of the absolute indices is at least $p+m$. The remainder is $O(e^{-3(p+m)/2})$ in $C^2$ by the geometric sums over $h,j$, including their quadratic weights. The surviving leading harmonic is a sine by reflection, and its coefficient is $j_m/2+o(|j_m|)$ by evaluation at the defining twists and exchange symmetry. The other stripe follows by exchange. For the checkerboard derivative both indices have absolute value at least $p$, giving $O(e^{-3p})$ in $C^2$ by the same summation. Both error scales are $o(|j_m|)$ by the [current equivalent](even-square-flux.md). The amplitude Hessian at zero converges uniformly to $\operatorname{diag}(\kappa,\kappa,\tau_{\rm cb})$ by the smooth band formula. Its first and second twist derivatives tend to zero because a twist derivative on a grid summand contributes $1/m$. On a fixed small amplitude ball all band derivatives through order five are bounded by the gap. After the substitution $D'=j_m u$, Taylor's integral remainder of degree two is $O(|j_m|^3)$ also in $C^2$ on bounded $u$ balls. This proves (11) using $j_m^2/\delta_m\to R_0$.

All global minimizers have bounded $u$ by (1), the construction in §5 and $|j_m|\asymp r^p/p$. Complete squares in (11). The reduced twist coefficient is $1-R_0/(8\kappa)<0$. The four minima of $F$ have the stated twist pairs and $u=-(\sin\alpha,\sin\beta,0)/(2\kappa)$. Each has positive definite Hessian, as follows from the completed squares and the positive curvature of the reduced twist energy. Choose disjoint small convex coordinate balls around them. Compactness and uniform convergence put every global minimizer in these balls for large $m$. Convergence of Hessians makes $F_m$ strictly convex in each ball.

For fixed amplitudes the block spectrum depends on $a,b$ only through their sines. The map $a\mapsto\pi-a$ sends the grid at $\alpha$ to that at $\pi-\alpha$ modulo $2\pi$ when $m$ is odd. Each ball is invariant under this twist reflection and its counterpart in $\beta$. Uniqueness within a ball forces any minimizer there to be fixed by both reflections. Exchange of axes in the block formula then forces $d_x=d_y$ at the positive pair. Translation by one site in the vertical direction flips $x,\theta$ and shifts $\alpha$ by $\pi$. Horizontal translation flips $y,\theta$ and shifts $\beta$ by $\pi$. Indeed the translated background differs by a flat connection with those cycle ratios, since $\exp(\mathrm iL\pi/2)=-1$. Thus all four balls are occupied. The leading stripe amplitudes are nonzero. Their signs distinguish the four plaquette patterns, since the deviation from $\pi/2$ is $2x(-1)^j-2y(-1)^i+2\theta(-1)^{i+j}$. Conversely those three coefficients fix the small amplitudes, and the remaining flat connection is determined up to gauge by its two twists. This proves the count.

A site-matrix test checks the block and symmetry conventions for both parities of $m$. [Program](../tools/check_twist_locking.py) / [Numerical values](../verification/twist-locking.txt)

## Reproduction

The two integer checkers expand the finite polynomial identity with different path representations and positivity tests. Selected algebraic and arithmetic identities are also checked in Lean. [Verification record](../VERIFICATION.md) / [Lean statements](../lean/GlobalSOS.lean)
