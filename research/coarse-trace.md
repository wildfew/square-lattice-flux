# A four-step trace inequality for arbitrary fluxes

Let $L$ be even, $V=L^2$, $N=V/4$ and $H$ the nearest-neighbor hopping matrix with arbitrary unit bond phases on the square torus. Use normalized trace $\tau$. Write $E(A)$ for the sum of the lowest $N$ levels and $E_U$ for its minimum at uniform quarter flux over both twists. Write $\Phi_p$ for the oriented flux through a face and define
$$
 C=\frac1V\sum_p\cos\Phi_p,\quad
 G=\frac1V\sum_p\cos^2\Phi_p,\quad
 h=\frac1{2V}\sum_{p\sim q}(1+\cos(\Phi_p+\Phi_q)).
$$
Each neighboring pair is counted once. Put $K=H^2-4I$ and let $T$ be the sum of the four straight length-four shifts carrying the ordered products of the original bond phases. Put $D=12I+T$, $R=K^2-D$ and
$$
 \xi_L=10^5(4/11)^{\lceil(L-6)/4\rceil}.
$$

**Theorem 1.** There is a universal constant $0.038<\alpha<0.040$ (numerically $0.03885292206$) such that for every field and every even $L\ge 12$,
$$
 \frac{E(A)-E_U}V\ \ge\
 -\alpha C+\frac{h}{250}+\frac{\tau R^2}{100000}-\xi_L
 \ \ge\ -\alpha C+0.003h+0.00004 G-\xi_L .
 \tag{1}
$$
The same right side bounds $\tau f_{-2}(H)-\omega_{-2}(\pi/2)$ from below for $f_\mu(x)=\min(x-\mu,0)$ and the infinite uniform reference. The comparison uses neither a gap nor a flux sign assumption on the tested field. The term $-\alpha C$ is the principal obstruction to extending its consequences to the entire space.

**Corollary 1 (all signed patterns).** If every plaquette has angle $+\pi/2$ or $-\pi/2$, let $W$ be the number of edges between unlike faces. For all sufficiently large even sizes every nonconstant such pattern satisfies
$$
 E(A)-E_U \ge 0.004 W-V\xi_L\ge 0.003 W .
 \tag{2}
$$
The latter inequality holds already for all even $L\ge118$. Indeed $C=G=0$ and $Vh=W$. The error $V\xi_L$ is below $0.001$ for $L=118,120$, and decreases along either residue class in steps of four. The result includes microscopic domains, corners and arbitrary networks with any holonomies. For a constant sign the optimum is $E_U$.

**Corollary 2 (one side of the mean-cosine constraint).** For all sufficiently large target sizes $L=2m$, $m$ odd, every field satisfying
$$
 C\le h/20+G/2000
 \tag{3}
$$
obeys $E(A)\ge E_2(L)\ge E_U-708526080(5-\sqrt{24})^m$. Indeed a competitive field ($E(A)\le E_U$) then has $0.001h+0.00002 G\le\xi_L$. Hence the largest absolute cosine tends exponentially to zero, and the sum of all adjacent penalties tends to zero. The nearest signs must agree on all adjacent faces and the field enters the [fixed-neighborhood theorem](fixed-neighborhood.md). In particular (3) covers all fields with nonpositive mean cosine, regardless of the individual angles.

## 1. Hermite interpolation with two noncommuting operators

Set $q=x^2-4$ and $g(q)=(\sqrt{4+q}-2)_+/2$ on $[-4,12]$. Bipartite symmetry gives $-\tau f_{-2}(H)=\tau g(K)$. For $8\le d\le16$ put
$$
 t=\sqrt d,\quad s=\sqrt{4+t},\quad
 S=(s-2)/4,\quad c=1/(16ts),\quad b=(c-S/(2d))/t.
$$
A scalar cubic touching $g$ at $q=\pm t$ satisfies
$$
 \begin{aligned}
 P_d(q)&=(q+t)^2[c+b(q-2t)]\\
       &=S+c(q^2-d)+bq^3+(2tc-3db)q,\\
 P_d(q)-g(q)&\ge 10^{-5}(q^2-d)^2 .
 \end{aligned}
 \tag{4}
$$
For $q\le0$, $b<0$, and $c>64/10^5$ suffices. For $q\ge0$, divide the difference by $(q-t)^2$ with the continuous value at $q=t$. After subtracting $10^{-5}(q+t)^2$ the result is
$$
 c+b(q+2t)+[4s(\sqrt{4+q}+s)^2]^{-1}-10^{-5}(q+t)^2 .
$$
It decreases in $q$, so only $q=12$ needs checking. Outward intervals on 8,192 equal subintervals of $[8,16]$ verify these signs. [Integer checker](../tools/verify_coarse_trace.py) · [Output](../verification/coarse-trace.txt)

Pair each eigenvalue $q$ of $K$ and $d$ of $D$ with weight $|\langle v_q,w_d\rangle|^2/V$ in orthonormal eigenbases, with repetitions. These weights have both normalized spectral marginals and integrate $u(d)v(q)$ to $\tau(u(D)v(K))$. In particular the quadratic error integrates to $\tau R^2$ by trace cyclicity. Thus
$$
 \tau g(K)\le \tau[S(D)+c(D)R+b(D)K^3+\ell(D)K]-10^{-5}\tau R^2,\quad
 \ell=2tc-3db.
 \tag{5}
$$
This argument concerns a trace. It requires no commutation of the magnetic translations or of $K$ and $D$.

## 2. The coefficients seen by four-step walks

For $F=S,c,b,\ell$ write $F(12+z)=\sum F_n z^n$. Let $r_n=\binom n{n/2}^2$ for even $n$, zero otherwise. Define
$$
 \bar F=\sum_{n\ {\rm even}}r_n F_n,\qquad
 b_*=\sum_{n\ {\rm odd}}r_{n+1} b_n/4,\qquad
 \alpha=8\bar c+48\bar b-16 b_* .
$$
At uniform quarter flux $K^2=D$ by the four-band identity. The four-step shifts commute on the plane, and the term linear in $K$ and the cubic trace vanish there by displacement or the same identity. Thus $\bar S=-\omega_{-2}(\pi/2)$. The normalized trace integral equals the mean of $S(12+2\cos u+2\cos v)$ over both angles.

On the plane, terms of $K$ have displacement of length two and zero diagonal. In $R$ the straight length-four terms have canceled. Its only displacement in $4\mathbb Z^2$ is zero, with diagonal $2\sum_{p\ni x}\cos\Phi_p$ and mean $8C$. The only such displacements in $K^3$ are zero and the four axial shifts by four. The diagonal has absolute value at most 96 and mean $48C+24h$. Indeed $K^3=H^6-12H^4+48H^2-64I$, whose return weights after cancellation are 24 for trivial holonomy, 48 for single faces, and 24 for two adjacent faces. The checker enumerates the translated loops before taking absolute values.

Divide each forward length-four entry of $K^3$ by its straight transport and call the resulting number $B_e$. It is 4 plus the products on **all** nonempty consecutive intervals of four faces along each of the two sides of the straight segment, with opposite conjugation conventions on the two sides. To see this, there are six walks with a backward axial step, ten with an immediate transverse return, and the subtraction of 12 straight walks. A transverse departure and return at distinct positions gives each of the indicated intervals once. Reverse segments give conjugates. Average over sites and the four directions. Then
$$
 |\langle\operatorname{Re} B_e\rangle+4C|\le14h,\qquad
 \langle|B_e|^2\rangle^{1/2}\le24\sqrt{2h}.
 \tag{6}
$$
For the first assertion write $z_i=e^{i\Phi_i}$ along a row with the appropriate conjugation. Products of length two have average real part $-1+h$. For length three use
$$
 z_1z_2z_3=-z_1-z_3-\bar z_2+\bar z_2(1+z_1z_2)(1+z_2z_3).
$$
The last product has mean absolute value at most $2h$. Products of length four have mean real part between $1-4h$ and 1 by factoring into two pairs. The multiplicities $8,6,4,2$ therefore give the first bound. For the second, each pair differs from $-1$ in root mean square by $\sqrt{2h}$ and the fourfold product differs from 1 by at most twice that amount. The odd-length sum on each side is
$$
 z_2+z_3+(z_1+z_4)(1+z_2z_3).
$$
The real part of $z_2+z_3$ is bounded in magnitude by $|1+z_2z_3|$. Across the two sides their imaginary parts cancel up to the sum of the two cross-segment pair errors, using $|\sin u-\sin v|\le|1+e^{i(u+v)}|$. The triangle inequality gives a factor at most $2(3+2+2+1)+2=18$, below 24. All estimates are for direction-averaged norms, so each translated pair of a specified orientation samples both axes.

## 3. Controlling arbitrary four-step fluxes

A closed coarse walk has integer windings around the coarse faces. Let $A$ denote the sum of their absolute values. Fill its winding with $A$ oriented coarse squares, each tileable by eight dominoes of adjacent microscopic faces. Since eight is even, the total holonomy $Z$ is a product of $8A$ unit factors $-e^{i(\Phi_p+\Phi_q)}$ or their conjugates. Choose the domino orientation with smaller mean squared error, or average over rotations. The triangle inequality gives
$$
 \|Z-1\|_2\le8 A\sqrt{2h},\qquad
 \langle 1-\operatorname{Re}Z\rangle\le64 A^2 h.
$$
Here the average includes translations by single microscopic steps. For the shifted cubic term take the four rotations of each coarse loop with a marked last step. The same domino orientation can be used for every loop. Cauchy–Schwarz and (6) bound the real error in replacing $Z B_e$ by $B_e$ by $384 A h$ after averaging. Marking the closing step bijects all coarse returns of length $n$ with the required shifted walks of length $n-1$.

Write $A_{n,j}$ for the sum over returns of length $n$ of $A^j$. The values for $j=1,2$ are $(8,8)$ at length four and $(192,240)$ at length six. For larger even $n$ use $A_{n,j}\le r_n\lfloor n^2/16\rfloor^j$ by splitting at repeated vertices into simple cycles and bounding their enclosed areas by their bounding rectangles. Thus the error coefficient multiplying $h$ from curved transports is at most
$$
 B_{\rm err}=\sum_{n\ge4,\ n\ {\rm even}}
 [64 A_{n,2}(|S_n|+8|c_n|+96|b_n|)+384 A_{n,1}|b_{n-1}|].
$$
The rational checker verifies $b_*>0$, $0.038<\alpha<0.040$ and
$$
 24\bar b+56 b_*+B_{\rm err}<-1/250.
$$
The term $56 b_*$ uses the four orientations and the first bound in (6). Coefficients through order 40 are obtained by square-root and division recurrences. On $|z|=11$ the moduli of $S,c,b$ are below 2, since $1\le|t|<5$ and $2\le |s|<3$. Cauchy's estimate and $r_n\le4^n$ bound each remaining even summand by $20000 n^4(4/11)^n$. The sum from 42 on is below twice its first majorant. The truncation error for each scalar linear combination in the checker is bounded by $1000(4/11)^{41}$.

On the torus retain orders $n<\lceil(L-6)/4\rceil$. All the walks then lift without winding. For the omitted orders, both the actual trace and its zero-curvature reference are bounded absolutely by geometric tails. In (5) use $\|K\|\le12$, $\|R\|\le160$, $\|T\|\le4$, $|\ell(12+z)|<160$ on the same circle. The total error from the two tails is below $\xi_L$. The nonnegative error budget for the curved transports can be extended to the whole series. Since $E(A)/V\ge-1/2-\tau g(K)$ and $E_U/V\le U_\infty=-1/2-\bar S$, this proves the first inequality of (1).

## 4. Extracting a one-face penalty from the remainder

A length-four displacement $(2,2)$ in $R$ comes only from six monotone paths. Up to a common phase, its value on a two-by-two square of faces with lower row $a,c'$ and upper row $b',d'$ (letters here are unit holonomies) is
$$
 1+b'+ab'+b'd'+ab'd'+ab'c'd'.
$$
Replace each consecutive pair by $-1$. The result is $b'+\overline{b'}$. The error is bounded by six adjacent-pair errors, counting multiplicity, since the two triple and quadruple comparisons each use two factors. Averaging over translations and rotations, its squared norm is at most $72h$. The inequality $|v+w|^2\ge |v|^2/4-|w|^2/3$ now yields $\tau R^2\ge4G-96h$ from the four diagonal displacements. This gives the second inequality of (1).

The [gap and winding argument](finite-radius.md) removes the linear obstruction on a common-sign neighborhood of radius $1/50$ radians. The grand-potential comparison in this proof uses chemical potential $-2$, which differs from the stationary value needed for arbitrary mixtures.
