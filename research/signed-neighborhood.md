# Stability for small independent changes of every signed quarter-flux pattern

Let $\sigma_p=\pm1$ be assigned independently on all faces of the even square, let $W$ count nearest-neighbor pairs of unlike signs, and write $\Phi_p=\sigma_p\pi/2+u_p$ modulo $2\pi$. The actual field must satisfy the torus flux constraint. Its rounded signs need not satisfy that constraint. The argument therefore compares **plane** lifts before returning to the torus.

**Theorem.** There is an absolute $\delta_s>0$ such that for $\max|u_p|\le\delta_s$,
$$
 E(A)-E_U\ \ge\ 0.002 W+9\times10^{-6}\sum_p u_p^2-o(1).
 \tag{1}
$$
The total error tends to zero uniformly in the sign pattern, the deviations and both holonomies. In particular for $L=2m$ with sufficiently large odd $m$, every competitive field in this class has one common sign and enters the [finite-radius theorem](finite-radius.md). Its energy is at least $E_2(L)$. The minimum over the class equals $E_2(L)$, and every minimizing field has the two-periodic rigidity and exponential localization proved there. The common radius for independent signs here need not be as large as $1/50$.

## 1. A comparison at the stationary slope, allowing a smooth lower approximation

Use $a=-\mu_0$ from the [joint supporting line](uniform-mixtures.md). Convolve $f(x)=\min(x+a,0)$ with a nonnegative even smooth probability density supported on $[-0.01,0.01]$, for instance a normalized $\exp(-1/(1-10^4 x^2))$ on the open interval and zero elsewhere. Denote the result by $F$. By concavity $F\le f$. They agree outside the indicated neighborhood of the kink. For a periodic pattern of fluxes on the plane use $\tau$ for the diagonal average per period. For signed fluxes with $u=0$ we claim
$$
 \tau F(H_\sigma)-\omega_{\mu_0}(\pi/2)\ge0.0035\,W/V.
 \tag{2}
$$
This statement allows arbitrary periods. Magnetic translations up to a site gauge make all diagonal averages well-defined. A pattern can also be repeated on a sequence of larger compatible tori, using an even repetition factor, and all continuous trace comparisons pass to the plane by polynomial approximation.

Use the [four-step trace method](coarse-trace.md) with $S=(s-a)/4$, $c=1/(16ts)$, $b=(c-S/(2d))/t$. Write $g_F(q)=-[F(y)+F(-y)]/2$ for $y=\sqrt{4+q}$. The cubic in (4) of that proof now satisfies
$$
 g_F(q)\le P_d(q)+\lambda(q^2-d)^2,\qquad \lambda=118/10^6.
 \tag{3}
$$
To check the branch $(y-a)/2$ use the same divided difference with a positive $\lambda$ correction. The function $r(q)=1/[4s(\sqrt{4+q}+s)^2]$ is convex by composition of the decreasing convex reciprocal square with the concave square root. Its tangent at $q=5$ has value $r_5$ and slope $v=-r_5/[3(3+s)]$. Minimizing the resulting quadratic in $q+t$ gives the sufficient inequality
$$
 c+bt+r_5-v(5+t)-(b+v)^2/(4\lambda)>0.
$$
The [integer calculation](../tools/verify_signed_grand.py) checks a margin $>1/20000$ for $8\le d\le16$ and the full certified interval of $a$. On the zero branch $q<0$, $b<0$ and $c>1/200$ give positivity. In the transition region $|y-a|\le0.01$, $-1<q<0$ and $g_F(q)\le0.01$. The cubic is at least $(\sqrt8-1)^2/200>0.01$. This proves (3) including the smoothing.

## 2. Exact residual and interface cost at arbitrary wall density

Put $h=W/V$. In a signed pattern $C=G=0$. The diagonal of $R$ is zero. The diagonal of $K^3$ is nonnegative by the length-six return formula, since the single-face real parts vanish and the double-face real parts are bounded below by $-1$. Its mean is $24h$. The coarse transports around every closed coarse walk are real signs because each coarse face contains sixteen signed quarter fluxes. Thus only $\operatorname{Re} B_e$ enters the shifted cubic term. On each side of a segment the real contribution, including half the constant 4, is twice the number of sign changes among four consecutive faces minus two if their product is negative. It is nonnegative, and both sides together have mean at most $6h$.

If $P_\square$ denotes the average product of the four signs on a two-by-two plaquette square, the exact residual is
$$
 \tau R^2=160h-16(1-P_\square)\le160h.
$$
Indeed $R=H^4-8H^2+4I-T$. The part removed by $T$ has squared trace norm per site four, as the only four-step paths between those axial sites are straight. The signed closed-walk sums at orders 2, 4, 6 and 8 yield the three coefficients $144,-160,16$ for the constant, adjacent sign product and square product. The checker re-enumerates the walks.

Use the same series notation and area bounds as in the four-step proof. Since $K^3$ has nonnegative diagonal, its coefficient can be bounded using $b_0+4b_2+\sum_{n\ge4,\text{ even}} r_n|b_n|$. The corresponding absolute coefficient for a single shifted entry is at most $\sum_{n\text{ odd}}r_{n+1}|b_n|/4$. Thus the excess of the smoothed reward over its uniform value, per $h$, is bounded above by
$$
 64\sum_{n\ge4,\text{ even}} A_{n,2}|S_n|+
 24\left(b_0+4b_2+\sum_{n\ge4,\text{ even}}r_n|b_n|
       +\sum_{n\text{ odd}}r_{n+1}|b_n|/4\right)+160\lambda.
$$
At both endpoints of the slope interval this is less than $-0.0035$, including the infinite-series tail. Convexity in $a$ gives the same bound throughout. This proves (2). [Exact replay record](../verification/signed-grand.txt)

## 3. Varying every plaquette independently

Let $H_+$ be the plane field with positive quarter flux everywhere, with $u_p$ added only on the positive faces. Define $H_-$ with negative background and deviations only on negative faces. Write $U_\pm$ for the two pure backgrounds. For any operator function $P$ consider the normalized difference
$$
 \mathcal D(P)=\tau\big[P(H_A)-P(H_\sigma)
  -P(H_+)+P(U_+)-P(H_-)+P(U_-)\big]
$$
on the plane. For $P_n(x)=T_n(x/4)$ with $T_n$ a Chebyshev polynomial, the diagonal difference is zero at every site whose radius-$(n+1)$ square has only one sign. This follows from equality of all closed walks in each matched pair. At most $W(2n+5)^2$ sites per period can fail this test, by assigning each exceptional square a sign-change edge. The count holds with repeated periodic images.

For each of the three differences, choose a relative axial gauge on the square. The link-angle changes are at most $(n+1)\|u\|_\infty$ and can be set to zero outside this local comparison. The two scaled operators are contractions and differ in norm by at most $(n+1)\|u\|_\infty$. For self-adjoint contractions $X,Y$ the Chebyshev recurrence gives $\|T_n(X)-T_n(Y)\|\le n^2\|X-Y\|$. Indeed the inhomogeneous recurrence for the difference has forcing $2(X-Y)T_j(Y)$ and initial difference $X-Y$ at order one. Propagate it with the second-kind polynomials $U_j(X)$ of norm at most $j+1$. This gives the bound $n+2\sum_{j=1}^{n-1}(n-j)=n^2$. Consequently, writing $F(4\cos\theta)=\sum_{n\ge0}a_n\cos(n\theta)$,
$$
 |\mathcal D(F)|\le K_F\|u\|_\infty W/V,\qquad
 K_F=3\sum_{n\ge1}|a_n|n^2(n+1)(2n+5)^2<\infty .
$$
Repeated integration by parts gives decay of every power because $F$ is smooth. Choose $\delta_s=\min\{1/50,0.001/(1+K_F)\}$. On both comparison fields $H_\pm$ the spectral gap proved in the [finite-radius argument](finite-radius.md) ensures $F=f$ on the spectrum. Applying its bulk inequality (3) to each supplies the total quadratic cost $9\times10^{-6}\langle u^2\rangle$. Together with (2) this proves a plane lower bound with coefficient $0.0025$ per sign-change edge.

Finally, for the **actual** field $A$ the normalized plane and finite traces of $F$ differ by at most $2\sum_{n\ge L}|a_n|$. Multiplication by $V=L^2$ still gives $o(1)$. Since $F\le f$, the canonical inequality transfers this to (1). For a common sign the finite-radius theorem applies, and the two-periodic optimum is eventually admissible. This also proves the following necessary condition for an unrestricted counterexample: at least one face must stay a fixed angular distance from both signed quarter fluxes, even when the two signs are chosen independently at every face.
