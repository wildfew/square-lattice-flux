# The stationary comparison for arbitrary continuous angles

Use the notation of the [four-step comparison](coarse-trace.md) and the [stationary-slope calculation](signed-neighborhood.md). On the periodic plane write $\Delta=\omega_{\mu_0}(A)-\omega_{\mu_0}(\pi/2)$. The following two bounds hold for arbitrary angles,
$$
 \tau R^2\le352h+144G,\qquad
 \Delta\ge0.0035h-0.09\sqrt{Gh}-0.18G. \tag{1}
$$
In particular $\Delta\ge0.001h$ whenever $1600G\le h$. The [twist estimate](grand-reduction.md) now gives $E(A)\ge E_2(L)$ throughout that sector for $L=2m$ with sufficiently large odd $m$. Indeed a competitive sequence in this sector must have $Vh\to0$ and $VG\to0$, which forces one common orientation in the [finite-radius theorem](finite-radius.md). The condition controls averages only and does not constrain the sign of $C$. It allows a small proportion of faces with completely arbitrary flux within a sufficiently dense network of opposite signs.

## 1. The exact eight-step identity

For three faces in a path put
$$
 t(a,b,c)=\cos(a+b+c)+\cos a+\cos b+\cos c.
$$
Let $t_I,t_L$ be its averages over straight and right-angle paths of two steps without reversal. In all averages include both axes and all translates. Let $P_1,P_2$ denote the means of $\cos a\cos b$ for nearest and diagonally neighboring pairs. Let $S_4$ be the mean cosine of the sum of the four angles of a unit square of faces. Then
$$
 \tau R^2=160h+16G+64P_1+64P_2+32t_I+64t_L-16(1-S_4).
 \tag{2}
$$
Indeed $\tau R^2=\tau(H^8-16H^6+72H^4-64H^2+12I)$. The [walk checker](../tools/verify_signed_grand.py) groups the terms by translation, rotation, reflection and conjugation. The ten weights are 152 for the empty winding, 288 and 8 for a single and double turn around one face, 192 and 32 for the sum and difference on an adjacent pair, 32 each for the sum and difference on a diagonal pair, 32 and 64 for the straight and bent triples and 16 for the square. Collecting terms yields (2), also on even tori with $L\ge12$.

The identity $t=4\cos((a+b)/2)\cos((b+c)/2)\cos((a+c)/2)$ gives $|t_I|,|t_L|\le2h$ by Cauchy–Schwarz. Since $|P_i|\le G$, this proves the first bound in (1). A second useful estimate is
$$
 |t_I|,|t_L|\le T_0=12G+6\sqrt{Gh}.
$$
To see it write $x_a=\cos a$. Then $t=4x_ax_bx_c+\sum_{\rm cyc} x_a(1-\cos(b-c))$. For adjacent angles $\langle1-\cos(b-c)\rangle\le h+2G$ by the sum formula. For the endpoints of the path the same bound holds with a factor four by the chord triangle inequality. Using $(1-\cos u)^2\le2(1-\cos u)$ gives $4G+4\sqrt{2G(h+2G)}\le T_0$.

## 2. Separating the linear response

Apply the scalar inequality (3) of the stationary-slope calculation with $\lambda=0.000118$. It bounds the reward $-\tau F$ from above and hence bounds $-\omega_{\mu_0}$ from above. Its excess over the uniform reward consists of the terms in (5) of the four-step comparison with $+\lambda\tau R^2$ in place of the negative remainder. We separate its term linear in $C$ exactly. In coarse walks with winding area $A$ and holonomy $Z$ we have
$$
 \|Z-1\|_2\le 8A\sqrt{2h},\qquad \|\operatorname{Im}Z\|_2\le16A\sqrt G .
$$
The second estimate follows by dividing every microscopic holonomy by $i$ (or $-i$ for inverse factors). Each coarse square contains sixteen factors, and the imaginary part of a product of unit numbers is bounded by the sum of the absolute imaginary parts.

* The $S$ term has the same loop error as in the signed calculation. The diagonal of $R$ has mean $8C$ and root mean square at most $8\sqrt G$. Replacing the coarse return by one in the $c$ term gives $8\bar c C$ with error at most $12\cdot8 A\sqrt{Gh}$ per walk before the coefficient.
* The diagonal of $K^3$ splits into the single-face term of mean $48C$ and root mean square at most $48\sqrt G$, and a nonnegative sum of pair penalties of mean $24h$. The first gives $48\bar b C$ with error at most $12\cdot48 A\sqrt{Gh}$ per walk. The second is bounded using exactly the signed diagonal coefficient. At lengths zero and two all returns have holonomy one.
* For the shifted entry $B_e$ separate its real part into odd and even interval lengths, including the constant in the even part. On either side the even part is $\sum_{j=1}^3(1+\operatorname{Re} w_j)-(1-\operatorname{Re}(w_1w_3))$, where $w_j$ is the $j$th consecutive pair product. The last parenthesis lies between zero and $2\sum_j(1+\operatorname{Re} w_j)$. The mean absolute even part across both sides is therefore at most $6h$, exactly the allowance in the signed calculation. The odd part has mean $-4C+4t_I$ by counting singles and triples. Its root mean square is at most $20\sqrt G$ since the real part of an odd product is bounded by the sum of the absolute cosines of its factors. For the imaginary part of $B_e$ use (6) of the four-step proof. Replacing the coarse holonomy by one on the real odd part and discarding its interaction with the imaginary part costs at most $(8\cdot20+16\cdot24)\sqrt2 A\sqrt{Gh}<800A\sqrt{Gh}$ per marked walk. The surviving shifted contribution is $-16b_* C+16b_* t_I$.
* The residual term is at most $\lambda(160h+144G+96T_0)$ by (2).

Thus the combined linear coefficient is $\alpha_a=8\bar c+48\bar b-16b_*$ at $a=-\mu_0$. The extra coefficient of $\sqrt{Gh}$ due to curved walks is bounded by
$$
 \sum_{n\ge4,\ {\rm even}} A_{n,1}
 \left[12(8|c_n|+48|b_n|)+800|b_{n-1}|\right]<0.010.
$$
Also $16|b_*|+96\lambda<0.0133$. Both bounds use the same series truncation and $20000 n^4(4/11)^n$ tail as before, evaluated at both endpoints of the certified slope interval by convexity. [Rational arithmetic](../verification/signed-grand.txt)

In particular $\Delta\ge-\alpha_a C+0.0035h-0.010\sqrt{Gh}-0.0133T_0-144\lambda G$. At constant angle $\pi/2+u$ the left side is $O(u^2)$ by stationarity and the last four terms are $O(u^2)$. Taking both signs of $u$ forces $\alpha_a=0$. Substitution gives (1).

## 3. Where this comparison stops

The scalar majorant used here cannot by itself prove the desired sign at every flux. At zero flux every coarse holonomy equals one, the diagonal of $R$ is 8, that of $K^3$ is 96 and each shifted entry is 24. The residual is 848. The exact excess of the majorant over the uniform reward is
$$
 8\bar c+96\bar b+96 b_*+848\lambda\in(0.061,0.063).
$$
The [checker](../verification/signed-grand.txt) encloses this affine expression at both slope endpoints. The actual zero-flux grand potential is strictly higher than the reference by the [uniform comparison](uniform-mixtures.md). This loss identifies a failure of the scalar bound and supplies no counterexample to B.
