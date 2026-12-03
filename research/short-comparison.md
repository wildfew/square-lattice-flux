# A finite-range lower bound at the stationary chemical potential

Use the unit square-lattice hopping model and the [four-step notation](coarse-trace.md) on the plane with periodic plaquette angles. Throughout $\tau$ is the spatially averaged diagonal, $K=H^2-4I$, $T$ is the sum of the four straight magnetic shifts through four steps, $D=12I+T$, $R=K^2-D$. Set
$$
 M=\tau R^2,\quad J=\tau KR^2,\quad d=G+h,\qquad
 \Delta=\omega_{\mu_0}(A)-\omega_{\mu_0}(\pi/2).
$$
Here $J$ is a spectral moment used only in this note and its applications. The adjacent-pair quantity $h$ and the mean squared cosine $G$ use the normalizations of the four-step proof. For $U=(K-4I)/8$ and $V_4=T/4$ define
$$
 \mathcal P=\frac1{100}\sum_{j=0}^2\sum_{i=0}^4 w_{ji}\,\tau(U^i R V_4^j R),\qquad
 w=\begin{pmatrix}
 3241&10703&-19675&8647&3900\\
 -4800&3629&3949&-13529&5382\\
 3210&1883&-7198&1216&2624
 \end{pmatrix}.
$$
All rows start at index zero. This observable requires only closed walks of length at most 24. It can also be computed by applying the operators to individual site vectors to depth 12 and taking inner products.

**Theorem 1.** Every periodic flux pattern satisfies
$$
 10^6\Delta\ \ge\ 16150h-
 \min\{\mathcal P,\ 49M-9\tau TR^2+2\tau T^2R^2,\ 45J-34M\}.
 \tag{1}
$$
In particular $10^6\Delta\ge d$ holds in the union of the following regions,
$$
 M\le194h,\qquad M\ge100000h,\qquad
 45J\le33M+16100h,\qquad \mathcal P\le16150h-d.
 \tag{2}
$$
This includes $h=0$ and arbitrary amplitudes on isolated plaquettes described below. A separate [four-angle certificate](flux-motif.md) proves a stronger margin for every two-periodic plaquette motif, without any restriction on its total flux. The sign of this particular polynomial over all other periods is not used in the [all-period proof](global-sos.md), which employs a different polynomial.

For any one of these bounds with a fixed positive coefficient of $d$, the [twist estimate](grand-reduction.md) implies $E(A)\ge E_2(L)$ for all sufficiently large $L=2m$ with $m$ odd. If $E(A)\le E_U$, then $L^2d\to0$ uniformly under the bound. Hence all plaquettes approach the same quarter flux and the [finite-radius theorem](finite-radius.md) applies. Any unrestricted global minimizer belonging to this region has the exact two-periodic gauge and exponential localization of that theorem. This does not assert that the unrestricted minimizer must belong to the region.

## 1. A common cubic and three different remainders

For $a=-\mu_0$, $g(q)=(\sqrt{4+q}-a)_+/2$, $-4\le q\le12$ and $8\le z\le16$, put
$$
 t=\sqrt z,\quad s=\sqrt{4+t},\quad S=(s-a)/4,\quad
 c=1/(16ts),\qquad b=(c-S/(2z))/t .
$$
With $P_z(q)=(q+t)^2[c+b(q-2t)]$ the following pointwise bound holds for **each** of the three choices below,
$$
 g(q)\le P_z(q)+10^{-6}p(q,z)(q^2-z)^2 ,
$$
$$
 p(q,z)=
 \frac{1}{100}\sum_{j,i} w_{ji}\left(\frac{q-4}8\right)^i
                         \left(\frac{z-12}4\right)^j,\quad
 49-9(z-12)+2(z-12)^2,\quad 45q-34 .
$$
The comparison uses one choice throughout each trace. It does not take the minimum inside the joint spectral integral.

For the first polynomial put $y=\sqrt{4+q}$. On the zero branch divide by $(q+t)^2$ and multiply by $16st^3$. On the active branch divide by $(q-t)^2$ after removing the tangent at $q=t$, and multiply by $16st^3(y+s)^2$. The two resulting polynomials to check are
$$
 B_-=t^2+(t-2s(s-a))(q-2t)+16st^3\,10^{-6}p(q,z)(q-t)^2,
$$
$$
 B_+=(y+s)^2[t^2+(t-2s(s-a))(q+2t)+16st^3\,10^{-6}p(q,z)(q+t)^2]+4t^3 .
$$
Set $t=s^2-4$, $z=t^2$, $q=y^2-4$. Both signs of the removable contacts follow by continuity. The [rational checker](../tools/verify_short_polynomial.py) converts the two expressions into tensor Bernstein form on $2.613\le s\le2.8285$, with $0\le y\le1.8$ and $1.7\le y\le4$, respectively. At each endpoint of the certified $a$ interval all Bernstein coefficients become positive after at most five alternating bisections. The expressions are affine in $a$. [Integer output](../verification/short-polynomial.txt)

For the two simpler choices, before the positive multiplications the zero branch is $c+b(q-2t)+10^{-6}p(q,z)(q-t)^2$. The active branch is
$$
 c+b(q+2t)+r(q)+10^{-6}p(q,z)(q+t)^2,\qquad
 r(q)=[4s(\sqrt{4+q}+s)^2]^{-1}.
$$
Use convexity of $r$ and its tangent at $q_0=5+0.7(z-8)$ for the quadratic in $z$ and $q_0=5/2$ for the affine function of $q$. The first lower bound is a quadratic in $q+t$ with positive minimum, and its zero branch is positive by $b<0$ and $p>0$. The second pair of cubics is checked on $[-4,0]$ and $[-1,12]$ by Bernstein subdivision, respectively. [8,192 intervals and margins](../verification/residual-cone.txt)

For finite matrices pair eigenvectors of $K,D$ with squared overlap as in the four-step proof. The matrix element of $R$ between those vectors is $(q^2-z)$ times their inner product. Thus the integral of $u(q)v(z)(q^2-z)^2$ equals $\tau(u(K)R v(D)R)$, even though $K,D$ need not commute. For periodic bond gauges apply the calculation in compatible even repetitions and pass to the plane. A general periodic pattern can be approximated by shifting its mean flux to rational multiples of $2\pi$. Continuous spectral traces converge by polynomial approximation. Bipartite symmetry identifies $\tau g(K)$ with $-\omega_{\mu_0}(A)$.

## 2. A sharper bound on the common cubic

We prove $\tau P_D(K)-\bar S\le-0.01615h$, where the left side denotes the paired trace above. Use the [continuous-angle decomposition](continuous-walls.md), with the following improvements. All root mean squares include translations and rotations. The mean of the cosine of two adjacent fluxes taken separately obeys
$$
 \left|(\cos a_1+\cos a_2)/2\right|\le|\cos((a_1+a_2)/2)|.
$$
The four terms in $R_{xx}$ split into adjacent pairs. The single-face part of $(K^3)_{xx}$ has weight eight on each of the four incident faces and two on each of the eight outer faces across their external edges, by the length-six enumeration. The incident faces admit two dominoes and the external faces four, rotating the pairing with the walk. Thus the two root mean squares are at most $8\sqrt{h/2}$ and $48\sqrt{h/2}$. For a coarse return with absolute winding area $A$ the cost of replacing its phase by one is at most $8A\sqrt{2h}$ in root mean square. Their products therefore cost at most $8A(8|c_n|+48|b_n|)h$.

For the shifted six-step entry $B_e$ of the four-step proof, write $z_1,\ldots,z_4$ for the four unit phases along one side and $w_j=z_jz_{j+1}$. The even-length contribution on that side is
$$
 2+w_1+w_2+w_3+w_1w_3=(1+w_2)+(1+w_1)(1+w_3).
$$
Its root mean square is at most $3\sqrt{2h}$. The odd sum is $z_2+z_3+(z_1+z_4)(1+w_2)$. Across both sides the last products cost at most $4\sqrt{2h}$. The sum of the two middle pairs has real and imaginary parts of root mean square at most $2\sqrt{2h}$ each, using the opposite conjugation on the other side and the two pairs across the segment. Thus $\|B_e\|_2\le(6+4+2\sqrt2)\sqrt{2h}<13\sqrt{2h}$ for $h>0$. The marked-loop cost is at most $208 A h$. Its uncurved real part has mean within $14h$ of $-4C$ as previously proved.

Write $A_{n,k}$ for the sums of the $k$th powers of absolute winding area, $r_n$ for return counts, and $S_n,c_n,b_n$ for the coefficients about $z=12$. With the linear term in $C$ removed by stationarity as in the continuous-angle proof, the coefficient of $h$ is bounded above by
$$
 \begin{aligned}
 &24\left(b_0+4b_2+\sum_{n\ge4,\ {\rm even}} r_n|b_n|\right)
 +56\sum_{n\ {\rm odd}}r_{n+1}|b_n|/4\\
 &+\sum_{n\ge4,\ {\rm even}}\left[
 64 A_{n,2}|S_n|+8 A_{n,1}(8|c_n|+48|b_n|)+208 A_{n,1}|b_{n-1}|
 \right].
 \end{aligned}
$$
The [checker](../tools/verify_residual_cone.py) counts the moment pairs through length ten, giving $(8,8),(192,240),(3728,5856),(67200,129120)$. It uses the rectangle bound thereafter and the same geometric tail beyond 40 as in the four-step proof. The expression is below $-0.01615$ at both endpoints of the slope interval and convex in between. This proves (1).

## 3. The moment window

Each column of $R$ is supported on the even-parity displacements of Manhattan length at most four with the four straight endpoints removed. On that set each point has at most two neighbors under $T$. For $T^2$ the four returns give the diagonal. The only nonzero displacements within this support are $(\pm4,\pm4)$ with at most two paths each, and at most two such neighbors per point. Row sums therefore give $|\tau TR^2|\le2M$ and $\tau T^2 R^2\le8M$. The second remainder in (1) is at most $83M$.

For the lower bound on $M$ use (2) in the [eight-step identity](continuous-walls.md). There $G+P_1\le h$ by squaring the adjacent cosine inequality, and $G+2P_1+P_2\ge0$ by averaging the square of the sum of the four cosines on an elementary square of faces. Thus $P_1+P_2\ge-h$. Also $1-S_4\le4h$ by factoring the fourfold phase into two neighboring pairs. The triple terms are bounded below by $-192h$ in total. This yields
$$
 M\ge16G-160h. \tag{3}
$$
If $M\le194h$, then $16150h-83M\ge48h\ge d$. If $45J\le33M+16100h$ the affine remainder gives $M+50h\ge d$.

For the upper cutoff let $X$ retain the four entries at displacements $(\pm2,\pm2)$ of $R$ and $Y=R-X$. Then
$$
 \tau Y^*Y\le512h,\quad \tau X^*KX=0,\quad
 \tau X^*K^2X\le22M .
$$
For the first estimate, the root mean square bounds per rotated displacement in units of $\sqrt{2h}$ are 4 at the origin, 6 at $(2,0)$, 4 at $(1,1)$ and 2 at $(3,1)$. Indeed the axial entry is 2 plus the singles and the pair on each of its two sides. The two pair errors cost two units, and the real and imaginary parts of the singles cost two each by the along-side and cross-side estimates above. For $(1,1)$ with central phase $z$ and compass neighbors $z_E,z_S,z_W,z_N$, a relative gauge gives
$$
 2+2z+zz_E+zz_S+\bar z_W+\bar z_N ,
$$
a sum of four pair errors. For $(3,1)$ the sum is $(1+z_1z_2)+z_1(1+z_2z_3)$. These are the monotone paths or length-four paths with one backtrack after subtracting $8H^2$. The multiplicities $1,4,4,8$ give $512h$. On the four retained positions $K$ has zero compression. The compression of $K^2$ has diagonal at most 20 and two unit axial entries in each row. This proves the other two estimates. If $M\ge100000h$ and $M>0$,
$$
 J/M\le2\sqrt{22\cdot512h/M}+12\cdot512h/M < 33/45 .
$$
The zero case follows directly from (3) when $h=0$. This proves (2).

## 4. Isolated plaquette changes and the outstanding test

An immediate example starts from either uniform quarter flux and allows arbitrary changes at plaquettes separated by graph distance at least three in the dual lattice. There is no requirement on the support of a gauge realizing these plaquettes apart from the torus product constraint. Write $u_p$ for the deviations. Then $h=2\langle1-\cos u_p\rangle$, $G\le h$, $P_1=P_2=0$, both triple terms vanish, and $1-S_4=2h$. Hence $M=128h+16G\le144h$. This covers a single defect in the plane and extensive families of quantized defects on tori.

The remaining sufficient inequality $16150h-\mathcal P\ge c\,d$ with any fixed $c>0$ is a finite-range trigonometric inequality averaged over translations at arbitrary periods. Proving it on a single field or on a finite list of periods cannot establish the general assertion. Conversely a violation of this particular polynomial test would identify a loss in the majorant. A genuine energy counterexample requires a separate spectral calculation.
