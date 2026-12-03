# A quantitative one-third flux theorem

The proof of Theorem 3 pairs the spectra of the hopping operator and the three-step transports. It reduces the energy bound to two finite Gram identities, with their bases and exact arithmetic checks in §5. [Main manuscript](../PAPER.md)

## 1. Statement and residual

On the square lattice let $H$ be the Hermitian nearest-neighbor hopping operator with unit moduli and arbitrary link phases. Write $z_f=e^{i\Phi_f}$ for the oriented product around a face. We use the trace per site $\tau$ and spatial means $\langle\cdot\rangle$. A mean over strips or adjacent pairs includes both axes with equal weight. Define
$$
 \begin{aligned}
 H_3(z,w)&=\tfrac12|1+z+\bar w|^2
 =\tfrac32+\Re(z+w+zw),& h&=\langle H_3(z_f,z_g)\rangle_{f\sim g},\\
 C&=\langle\Re z_f\rangle,&
 \delta&=\langle1-\Re(z_1z_2z_3)\rangle_{\rm straight},\\
 \xi&=\left\langle1-\Re\prod_{f\in[3]\times[3]}z_f\right\rangle .
 \end{aligned}
$$
The last product is over nine faces. Denote by $U$ either constant $e^{\pm2\pi i/3}$ field and by $f_\mu(x)=\min(x-\mu,0)$.

**Theorem 3.** There is a chemical potential $\mu=-a$ with $1.30170167<a<1.30170168$, specified by (8), for which every periodic pattern of face phases on the plane satisfies
$$
 \Delta_3=\tau f_\mu(H)-\tau f_\mu(H_U)\ \ge\ h/1000. \tag{1}
$$
The energy density at one-third filling exceeds the uniform value by at least $h/1000$. The two constant orientations are the only periodic minimizers.

Let $T$ sum the four straight transports of length three, $X=H^3-6H$, $R=X-T$. All three are Hermitian. We have
$$
 \tau R^2=24h. \tag{2}
$$
At a neighbor the nine paths of length three give seven copies of the direct link and two detours. After subtraction the relative amplitude is $1+z+\bar w$ with adjacent faces on opposite sides of the link. At each of the eight displacements of type $(2,1)$ the three paths have relative sum $1+z+zw$ up to conjugation and orientation. Its squared modulus is again $2H_3(z,w)$. The four straight entries cancel. Averaging these twelve squared entries gives (2). The two zero pairs of $H_3$ are $(s,s)$ for $s=e^{\pm2\pi i/3}$, by the equilateral triangle identity.

At $U$ we have $R=0$ and the coarse shifts commute. The three-column Bloch determinant gives
$$
 P(E)=E^3-6E=2\cos(3k_x)+2\cos(3k_y).
$$
Indeed the diagonal is $2\cos(k_y+2\pi j/3)$ and the horizontal three-cycle has total phase $3k_x$. At right side $4$, the factorization $(E+2)(E^2-2E-2)$ gives the maximum of the first band and the minimum of the second, by the signs of $P'$ on these branches. The gap is $(-2,1-\sqrt3)$ and $\mu$ lies in it. Each branch has density $1/3$.

Throughout we may first work with periodic links on arbitrarily large even repetitions. In the limit a polynomial trace uses only plane walks. For arbitrary periodic faces, perturb the mean slightly to a rational multiple of $2\pi$. On an enlarged cell the product of all faces is one, hence periodic links exist by successive row integration. Closed-walk averages vary continuously with the phases. Uniform polynomial approximation deals with continuous spectral functions, also with a continuous function of two spectral variables under the pairing below. No quantitative gap is assumed for the competitor.

## 2. A signed comparison of two spectra

Pair eigenvalues $x,t$ of $H,T$ with weights $|\langle v_x,w_t\rangle|^2/V$ in orthonormal bases on $V$ sites. Write $\mathbb E$ for this weighted mean. Multiplication by the bipartite sign reverses both matrices. Thus the paired law is invariant under $(x,t)\mapsto(-x,-t)$ and $-\tau f_\mu(H)=\mathbb E(x-a)_+$. For $|t|\le4$ let $y=y(t)$ be the largest root of $P(y)=t$, so $2\le y\le1+\sqrt3$. Set
$$
 d=3y^2-6,\qquad c=(y-a)/d^2,\qquad b=(1-6y(y-a)/d)/d^2,
 \qquad k=c+yb,\qquad S=(y-a)/3.
$$
The quintic
$$
 I_t(x)=(x^2+yx+y^2-6)^2[c+b(x-y)]
$$
matches $(x-a)_+$ and its derivative at all three roots. The other two roots lie below $a$. Define the signed polynomial
$$
 p(u,v)=-2474+6980u^2-7254u^4+2681u^6-1439uv+611u^3v+165v^2.
$$
For every $|x|,|t|\le4$ and throughout the interval of $a$ in §1,
$$
 \frac{(x-a)_++(-x-a)_+-I_t(x)-I_{-t}(-x)}2
 \le 10^{-6}p(x/4,t/4)(P(x)-t)^2 . \tag{3}
$$

Here are details of the finite scalar check. By symmetry take $x\ge0$. Divide the unsymmetrized error by $(P(x)-t)^2$. With $l=x-y$, $C_0=(y-a)d$, $B=d-6y(y-a)$, $W=l^2+6yl+9y^2+2d$, the two resulting expressions are
$$
 -\frac{C_0+Bl}{d^3l^2}\quad(x\le a),\qquad
 -\frac{C_0 W+B(lW+6yd)}{d^3(l^2+3yl+d)^2}\quad(x\ge a).
$$
The reflected term always uses the first expression with $(-x,-t)$. These formulas cancel the double contacts and extend across the removable zeros. Write $y(t)=m+v$, $y(-t)=m-v$, where $m^2=6-3v^2$ and $t=12v-8v^3$. The interval $|v|\le36603/10^5$ covers $[-4,4]$ in $t$ monotonically. After clearing the positive denominators, reduce the claimed difference to $A+mB_1$. Enclose $m$ by multiplying bounds for $\sqrt6$ from integer square roots at scale $10^{20}$ and the ninth binomial partial sum for $\sqrt{1-v^2/2}$, subtracting $2(7/100)^{10}$ from the lower partial sum. This follows by summing the geometric majorant of the negative tail. Both endpoint substitutions yield polynomials. Check both branches on the enlarged intervals $[0,1.30170168]$ and $[1.30170167,4]$ and at both endpoints of $a$, using affinity. The [rational Bernstein check](../tools/third_scalar.py) gives degrees $(10,28)$ and $(12,41)$ and needs subdivision depth at most four. Bernstein basis functions are nonnegative and sum to one. This proves (3).

Let $p_{ij}$ be the coefficients of $p$. Integrating (3) gives
$$
 -\tau f_\mu(H)\le\mathcal C+10^{-6}\mathcal R,\qquad
 \mathcal C=\mathbb E I_t(x),\qquad
 \mathcal R=\sum_{ij}\frac{p_{ij}}{4^{i+j}}\tau(H^iR T^j R). \tag{4}
$$
Indeed $\langle v_x,Rw_t\rangle=(P(x)-t)\langle v_x,w_t\rangle$. This step retains the order of the two residuals. For the closed-walk implementation only, cyclicity expands each moment as
$$
 \tau\big[(H^{i+6}-12H^{i+4}+36H^{i+2})T^j
 -2(H^{i+3}-6H^{i+1})T^{j+1}+H^iT^{j+2}\big].
$$
The signs of the mixed moments are material. A scalar upper bound on $|p|$ loses this information.

## 3. Tracing the interpolant and cancelling the first variation

In a product with a function of $T$, only displacements in $3\mathbb Z^2$ contribute. Let $D$ be the diagonal of $H^4$ minus $24I$ and let $L$ be $H^5-10T$ restricted to the four axial displacements of length three. Then
$$
 \mathcal C=\tau[S(T)+k(T)D+b(T)L]. \tag{5}
$$
In fact the first six power means of the three roots of $P(x)=t$, starting with degree zero, are $1,0,4,t,24,10t$. Their mean interpolant is $S(t)$. The first four projected powers of $H$ agree with these power means evaluated at $T$. The two exceptions at orders four and five are $D,L$, with coefficients $k,b$. At $U$, $D=L=0$ and $-\tau f_\mu(H_U)=\bar S$, the angular mean of $S(2\cos u+2\cos v)$.

We have $D_{xx}=2\sum_{f\ni x}(\cos\Phi_f+1/2)$, of mean $8(C+1/2)$. Pairing the four faces in two adjacent pairs and using $(1+\cos\Phi+\cos\Psi)^2\le 2H_3$ gives $\langle D_{xx}^2\rangle\le32h$ after averaging both pairings. Divide the marked axial entry of $L$ by the corresponding straight transport. The result, with the two adjacent strips denoted by $z_1,z_2,z_3$ and $w_1,w_2,w_3$, is
$$
 B=3+\sum_{1\le i\le j\le3}\left(\prod_{r=i}^j z_r+\prod_{r=i}^j\bar w_r\right).
$$
Of the 25 paths, 13 have the straight phase and the other twelve correspond to the indicated intervals. Hence
$$
 \langle\Re B\rangle=3+6C+4\langle\Re z_fz_g\rangle_{f\sim g}+2(1-\delta)
 =-2(C+1/2)+4h-2\delta. \tag{6}
$$

Use Taylor coefficients $F_n=[t^n]F(t)$ at zero and $r_n=\binom n{n/2}^2$ for even $n$, zero otherwise. Set $\bar F=\sum_n r_n F_n$ and $b_*=\sum_{n\ge2,\ n\ {\rm even}}r_n b_{n-1}/4$. In each coarse return set the closing phase $Z$ to one, keeping the local $D$ or $B$ factor intact. This replacement gives
$$
 \mathcal C_0=\bar S+8\bar k(C+1/2)+4b_*[-2(C+1/2)+4h-2\delta]. \tag{7}
$$
Each coarse return with its last step marked contributes once, giving $r_n$ terms for $b_{n-1}$. Choose $a$ by
$$
 \bar k=b_* . \tag{8}
$$
The two sides are affine in $a$. The bounds below give opposite signs of the difference at the two stated endpoints, proving existence and uniqueness. Equation (8) removes the full term linear in $C+1/2$. It is the stationary choice along the family of constant fields. Indeed the cancelled scalar quotients in §2 are bounded in absolute value, so the error of interpolation is $O(h)$ by (2). The return errors are also quadratic under a constant angular perturbation, directly from $D,B=O(|\Phi-2\pi/3|)$ and the area bounds below.

## 4. A local inequality for a marked long walk

For a coarse return let $A$ be the sum of the absolute winding numbers of its coarse squares. Each coarse square spans nine faces. By telescoping the product of square phases and using Cauchy–Schwarz,
$$
 \langle1-\Re Z\rangle\le A^2\xi .
$$
All estimates include translates and rotations of the return. Erase immediate inverse pairs and conjugating tails. A return with empty cyclic core has $Z=1$ exactly. For a nonempty core the $S$ term costs at most $A^2\xi$ per coefficient in absolute value. For $kD$, put $u=1-\Re Z$. The elementary bound $u|D_{xx}|\le2u+D_{xx}^2/4$ follows from $u^2\le2u$, so the cost is at most $2A^2\xi+8h$.

For the last, marked, term define $H_0$ to be the mean $H_3$ on the four adjacent pairs along the two strips, $H_1=H_3(z_2,w_2)$, $H_2=(H_3(z_1,w_1)+H_3(z_3,w_3))/2$. Let $D_3$ be the mean of the two penalties $1-\Re\prod_{j=1}^3z_j$ and $1-\Re\prod_{j=1}^3w_j$. The first finite identity of §5 gives, for **seven arbitrary unit complex numbers**, including $Z$,
$$
 \Re[(Z-1)B]\le\tfrac35(1-\Re Z)+\tfrac14 H_0+\tfrac74 H_1
                         +\tfrac14 H_2+\tfrac94 D_3. \tag{9}
$$
This allows the closing phase to be correlated with the entire strip. Its averaged cost is at most $\tfrac35 A^2\xi+\tfrac94(h+\delta)$. Only an upper bound is needed because $b_{n-1}>0$ for even $n\ge4$.

For even $n\ge4$ let $J_n$ count rooted returns with nonempty cyclic core and let $Q_n$ bound the sum of $A^2$ on them. The [series calculation](../tools/third_loops.py) proves the following componentwise bounds,
$$
 \begin{aligned}
 10^6\sum Q_n(|S_n|,|k_n|,b_{n-1})&\le(230,128,772),\\
 10^6\sum J_n(|k_n|,b_{n-1})&\le(54,378),\\
 8\cdot10^6 b_*&\ge6457,\qquad 16\cdot10^6 b_*\le12916 .
 \end{aligned} \tag{10}
$$
For reproducibility, the derivation of the finite bounds follows.

* Write $p_n(l)$ for the number of words of length $n$ reducing to any fixed freely reduced word of length $l$. On the degree-four tree $p_0(l)={\bf1}_{l=0}$, $p_{n+1}(0)=4p_n(1)$ and $p_{n+1}(l)=p_n(l-1)+3p_n(l+1)$ for $l>0$. A fixed rooted cyclically reduced return of length $j>0$ occurs with multiplicity $L_{nj}=p_n(j)+\sum_{m\ge1}2\cdot3^{m-1}p_n(j+2m)$. The first tail letter adjacent to the core excludes two directions and each subsequent one excludes one. Count rooted cores $C_j$ recursively by $r_n=p_n(0)+\sum_{j\ge4}L_{nj}C_j$, using $L_{nn}=1$. Thus $J_n=r_n-p_n(0)$.
* At lengths $j=4,6,8,10,12,14$ direct enumeration of the cores gives squared area sums $8,96,1536,18240,214824,2376864$. For larger $j$ use $C_j\lfloor j^2/16\rfloor^2$. Splitting a closed walk at repeated vertices decomposes it into simple loops. Each loop's area is at most its bounding rectangle area, at most the square of its perimeter divided by sixteen. The triangle inequality for winding multiplicities proves the bound for their sum. Weight the core sums by $L_{nj}$ to get $Q_n$.
* Write $z=y^2-4$. Differentiating the cubic gives $k=(2y-ay^2/2)''$ and $b=(y^2/2-ay)''$. The two functions $y,z$ satisfy $(32-t^2)u''-tu'+\ell u/9=0$ for $\ell=1,4$ respectively, with initial data $(\sqrt6,1/12)$ and $(2,\sqrt6/6)$. Thus $u_{n+2}/u_n=(9n^2-\ell)/(288(n+2)(n+1))$. This also proves absolute convergence on the spectral interval.
* Compute through $N=146$ using rational endpoints of width $10^{-30}$ for $\sqrt6$ and both endpoints for $a$. Each coefficient is separately affine in these parameters, and sums of absolute values are separately convex. For future odd $j$ the ratio $z_j/y_j$ loses a factor $1-3/(9j^2-1)\ge1-j^{-2}$ per step. The check $z_{N+1}(1-1/N)>2a y_{N+1}>0$ and the integral bound on the sum of $j^{-2}$ prove the remaining signs. For each separate absolute series component, after multiplying by $4^n n^4$ the ratio two orders later is at most $(n+1)((n+2)/n)^4/(2n)<3/5$ for $n\ge N$. The checker bounds twice the last weighted majorant by $10^{-12}$ in unscaled units. This controls all tails in (8) and (10), including the differentiated series.

Combining (9)–(10) gives
$$
 10^6(\mathcal C-\mathcal C_0)\le950\xi+1285h+851\delta.
$$
The three roundings use $230+2(128)+3(772)/5$, $8(54)+9(378)/4$ and $9(378)/4$. By (4), (7) and (8),
$$
 10^6\Delta_3\ge5606\delta-14201 h-950\xi-\mathcal R. \tag{11}
$$

## 5. The two exact Gram identities

The first identity expresses the right side of (9) minus its left side as an averaged quadratic form. The second one is
$$
 5606\delta-15201h-950\xi-\mathcal R
 =\frac1{1024000000000}\sum_{\nu=1}^{9}
       \langle v_\nu^*A_\nu v_\nu\rangle_{\rm sym}\ge0 . \tag{12}
$$
All matrices are given by integer lower triangles in [third-gram.json](../verification/third-gram.json). The following rules specify the identities without any floating-point solver.

1. For (9) take the character list $1$, the six consecutive interval products of the first strip, then the six conjugate products of the second strip, ordered by start then end. Append a copy multiplied by $Z$. Average the quadratic form over simultaneous strip reversal, strip exchange together with conjugating $Z$, and conjugation of all variables. These transformations preserve the target. Divide by $40000000000$.
2. For (12) take six-step paths ending at $(i,j)$ with $0\le j\le i<6$, $i+j\le6$, $i+j$ even, in lexicographic order. Sort from the last step with direction order east, west, north, south. In axial gauge take horizontal links to be one. A vertical step at $x$ records the oriented strip from column zero to $x$ in its row. Keep the first occurrence of each resulting character at each endpoint. Average each form over translations and the eight square symmetries. Differences of paths at the same endpoint are closed walks, so their characters are gauge invariant.
3. Label each character by its total face exponent modulo three, omitting $Z$ in (9). Use the first representatives of the first two distinct residues as pivots. Remove those two characters from the list. For each remaining character subtract the pivot of its residue, or add both pivots if it has the third residue. The resulting vectors vanish at both orientations by $1+s+s^2=0$. For (9) the dimension is 24. For (12) the dimensions are $47,46,37,28,28,18,19,13,4$.
4. In the [first implementation](../tools/verify_third.py), expand the forms by differences of exponents. Combine frequencies related by the indicated symmetries, since the target is averaged by the same group. Subtract the target times the denominator. All 58 and 110 classes, respectively, have zero difference. The first positivity check uses conservative integer Schur complements. For a positive pivot $p$ with remaining column $r$ and trailing block $C$ of dimension $m$, it passes $C-\lfloor rr^T/p\rfloor-mI$ to the next step, rounding entrywise. The exact complement dominates this matrix because the symmetric matrix of fractional parts has operator norm at most $m$ by its row sums. Induction from the last positive pivot proves positivity of the input. The [second implementation](../tools/audit_third.py) checks all oriented strip frequencies, reconstructs the short moments by open paths in the other axial gauge and subtracts an integer triangular square from a scaled matrix, leaving a strictly diagonally dominant matrix with positive diagonal. See the [primary](../verification/third.txt) and [second](../verification/third-audit.txt) records. A [third reconstruction and alternate scalar and walk calculations](third-review.md) check the same inputs independently of these implementations.

By (12), the right-hand side of (11) is at least $1000h$. This proves (1). For any occupation $0\le\Gamma\le I$ of density $\rho$, the variational inequality gives
$$
 \tau H\Gamma\ \ge\ e_U(1/3)+\mu(\rho-1/3)+h/1000.
$$
The uniform occupied band attains equality at $1/3$. The vanishing edge penalty and connectedness give the periodic equality case. Section 7 of the [main manuscript](../PAPER.md#7-growing-boxes-and-open-questions) passes the bound to open boxes using a perimeter estimate.

The dense matrix calculations check the trace order and displacement formulas. Their last column compares with the plane reference, so it includes finite winding effects. [Numerical values](../verification/third-sites.txt)
