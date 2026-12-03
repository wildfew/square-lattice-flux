# A sharp ten-step trace bound at arbitrary period

Write $K=H^2-4I$, $R=K^2-12I-T$ and let $\tau$ be the plane trace per site, as in the [short comparison](short-comparison.md). The four straight length-four shifts sum to $T$. Use
$$
 M=\tau R^2,\qquad J=\tau KR^2,\qquad
 \Delta=\omega_{\mu_0}(A)-\omega_{\mu_0}(\pi/2),\qquad d=G+h.
$$
All results below hold for periodic plaquette phases, including irrational mean flux. Angular brackets average over translations and the rotations and reflections of the displayed pattern. Write $z_a=e^{i\Phi_a}$, $x_a=\cos\Phi_a$, $y_a=\sin\Phi_a$. For nearest neighbors put
$$
 w_{ab}=1+z_a z_b,\quad h_{ab}=\Re w_{ab}=|w_{ab}|^2/2,\quad
 h=\langle h_{ab}\rangle,\quad G=\langle x_a^2\rangle,\quad
 Z=\langle h_{ab}(1-x_a)\rangle.
$$
The last average includes both orientations of the edge. Write $D_2=\sum_{i=1}^2\langle|z_{a+2e_i}-z_a|^2\rangle$.

**Theorem 1.** One has
$$
 J+120 Z+10D_2\le4032h,\qquad M\le416h+16G. \tag{1}
$$
The constant 4032 cannot be reduced. For $h>0$, equality in $J\le4032h$ holds exactly at zero plaquette flux. For $h=0$ one has $J=0$ and $M=16G$.

**Theorem 2.** Let $O,A,B,X$ be the contributions to $M$ from displacements of types $(0,0)$, $(2,0)$, $\{(1,1),(3,1)\}$ and $(2,2)$ respectively, including all images under square symmetry. Then
$$
 10^6\Delta\ge16150h-
 \min\{55O+65A+70B+77X,\ 17J-M,\ 30J-43M,\ 43J-76M\}. \tag{2}
$$
Consequently
$$
 -0.008610\le\inf_{d>0}\Delta/d<0.0037414440 . \tag{3}
$$
Moreover $10^6\Delta\ge d$ on the **union** of the following sets,
$$
 M\le209h,\qquad M\ge2071h,\qquad 53G\le h,\qquad J\le950h .
 \tag{4}
$$
The [torus transfer](grand-reduction.md) and [fixed-radius result](finite-radius.md) imply the sharp reverse bound and rigidity on this union, for sufficiently large $L=2m$ with $m$ odd. Indeed for a competitive sequence there, $L^2d\to0$, forcing all faces close to one common orientation. The two-periodic optimizer is included by taking the union also with the [four-angle class](flux-motif.md). For the unrestricted positive bound see the [seven-step Gram decomposition](global-sos.md).

## 1. Exact return identities

For a displacement $r$ write $P_r=\langle x_a x_{a+r}\rangle$ and $D_r=\langle1-\Re(z_a\bar z_{a+r})\rangle$. Use subscripts $1,2,s,k$ for a nearest neighbor, a diagonal, a two-step axial neighbor and a knight displacement $(1,2)$. To avoid confusion, use $D$ for the diagonal $D_{(1,1)}$ and $D_s$ for the axial average, so the **sum** $D_2$ in (1) equals $4D_s$. Define
$$
 D_x=G-P_2,\qquad D_y=\tfrac12\langle(y_a-y_b)^2\rangle
 \quad(a,b\text{ nearest neighbors}).
$$
Thus $h=G+P_1+D_y$. For a face set $F$ write $S_F=\langle\Re\prod_{a\in F}z_a\rangle$. Use $Q,L,N,I,T'$ for the four-face square, L, zigzag, line and T shapes, respectively. Their coordinates in order are
$$
 (00,01,10,11),\ (00,01,02,10),\ (00,01,11,12),\
 (00,01,02,03),\ (00,01,02,11).
$$
Set $\delta_F=1-S_F$ for these five shapes and $\delta_6=1+S_{2\times3}$. For three faces let
$$
 t(a,b,c)=\Re(z_a z_b z_c)+x_a+x_b+x_c.
$$
Use $t_I,t_L,t_R$ for its averages on a straight path, a bend, and a return $a,b,a$. The [integer enumeration](../tools/verify_ten_step.py) gives
$$
 \begin{aligned}
 O&=16G+32P_1+16P_2,\\
 A&=32h+32P_1+32P_2+16D+32t_L-8\delta_Q,\\
 B&=96h-16D+32t_I+16t_L,\\
 X&=32h+16t_L+16P_2-8\delta_Q.
 \end{aligned} \tag{5}
$$
For the ten-step moment use $\tau K(12I+T)^2=0$ by displacement. Hence $J=\tau K^5-24\tau K^3-2\tau K^3T$. Its 25 winding classes split according to parity of the total winding. Their exact even contribution is
$$
 \begin{aligned}
 J_e={}&1096h+640(P_1+P_2)+160(P_s+P_k)+160G\\
 &-160\delta_Q-160\delta_L-80\delta_N-24\delta_I
 -80\delta_{T'}+40\delta_6 .
 \end{aligned} \tag{6}
$$
For $r=12,10,02$ write $U_r=2\langle h_{00,01} x_r\rangle$, using two-digit face coordinates. Define $V_5=\langle\Re(z_{00}w_{02,01} w_{10,11})\rangle$. The odd contribution is
$$
 J_o=320t_L+48t_I+80t_R+160U_{12}+160U_{10}+80U_{02}+160V_5. \tag{7}
$$
To reproduce the identities, take horizontal bonds equal to one and count the signed row of faces crossed in the axial gauge on each vertical hop. For (5) subtract the winding vectors of two paths to the same endpoint, including the on-site subtraction of 12. For (6)–(7) the closing axial transport is one in this gauge. Combine exponents under translation, square symmetry and overall sign. The checker compares the resulting integer tables with expansions of both sides, including the constant term. The orientations in $V_5$ yield one straight and one bent triple. [Exact output](../verification/ten-step.txt)

## 2. Controlling the ten-step moment

The triple factorization in the [eight-step identity](continuous-walls.md) gives $|t_L|,|t_I|\le2h$. Also $t_R=2h-2Z$ after averaging, $U_r\le2h$, and $V_5\le2h$ by Cauchy–Schwarz. Thus
$$
 J_o\le2016h-160Z . \tag{8}
$$
The real two-point functions satisfy
$$
 P_1+P_2=h-D_x-D_y,\quad P_s+P_k\le G+P_1=h-D_y,
 \qquad D_s\le2D,\quad D\le D_x+2D_y. \tag{9}
$$
For the second inequality use Fourier coordinates $a=\cos k_1$, $b=\cos k_2$. The multiplier for $P_s+P_k$ is $[(2a^2-1)(1+b)+(2b^2-1)(1+a)]/2\le1+(a+b)/2$. For the axial and diagonal differences use $2-a^2-b^2\le2(1-ab)$, then apply $1-ab\le2-a-b$ to the sine component. These apply to discrete Fourier sums on any rectangular period. Summing (5) and applying (9) already proves the estimate for $M$.

**The T shape.** Let $o$ be the central face, $a,c$ opposite neighbors and $b$ a perpendicular neighbor. Then
$$
 S_{T'}+\langle\cos(2\Phi_o)\rangle
 =\langle\cos(2\Phi_o)-\Re(z_a z_c)\rangle+
   \langle\Re(z_a z_c w_{bo})\rangle .
$$
The first term is at most $D_s$, since $(\cos 2u+\cos 2v)/2=\cos(u+v)\cos(u-v)$. In the second, first insert $\bar z_o^2$ in place of $z_a z_c$. The resulting term is $2G-1+2P_1+1-h=h-2D_y$. For the error use
$$
 (z_a z_c-\bar z_o^2)w_{bo}
 =\bar z_o (z_a w_{co}-\bar z_o w_{ao})w_{bo}.
$$
The first product on the right has real mean at most $2h$. The real mean of the product being subtracted is at least
$$
 (2G-1)+2(2P_1+1-h)+(2G-1-D)=2h-4D_y-D,
$$
by expanding $(\bar z_o+z_a)(\bar z_o+z_b)$ and using the same double-angle identity at the diagonal pair. Consequently
$$
 2G-\delta_{T'}\le h+2D_y+D_s+D\le h+8D_y+3D_x. \tag{10}
$$

**The six faces.** Separate the rectangle into a square of phase sum $u$ and a domino of sum $v$. Expanding $\cos(u+v)$ and applying Cauchy–Schwarz gives
$$
 \delta_6\le h+\delta_Q+\sqrt{8\delta_Q Z}.
$$
Indeed $\langle\sin^2 u\rangle\le2\delta_Q$ and $\sin^2v=h_{ab}(1-\cos v)\le2h_{ab}(2-x_a-x_b)$ by the chord triangle inequality. The mean of the last expression is $4Z$. Therefore $40\delta_6\le40h+120\delta_Q+40Z$ by completing a square.

Combining (6)–(10) gives the stronger inequality
$$
 J\le4032h-120Z-400D_x-160D_y-40\delta_Q
          -160\delta_L-80\delta_N-24\delta_I . \tag{11}
$$
Since $D_2=4D_s\le8D\le8D_x+16D_y$, this proves (1). At zero flux $h=2$ and $J=8064$. If $h>0$ and equality holds in $J\le4032h$, then $Z=D_x=0$. An edge with $h_{ab}>0$ has both cosines equal to one. Diagonal steps propagate the two values throughout the two parities of the plane. When $h=0$, the pair rule is $z_b=-\bar z_a$ everywhere. Substitution into (5)–(7) gives the claimed values.

## 3. Four scalar inequalities and the geometry of a residual column

Use the common cubic from the [short comparison](short-comparison.md) and let $v=(z-12)/4$ for $8\le z\le16$. The following four choices $p(q,z)=l q+f(v)$ individually majorize the scalar remainder in its units of $10^{-6}(q^2-z)^2$.

| $l$ | $f(v)$ | bounds for $O,A,B,X$ |
|---:|---|---|
| 0 | $48.75-34v+18v^2-6v^3+10.5v^4$ | $55,65,70,77$ |
| 17 | $-35.5-29.4v+51.7v^2$ | $-1,-1,-1,-1$ |
| 30 | $-77-26.3v+55.6v^2$ | $-43,-43,-43,-43$ |
| 43 | $-104.8-2.4v+73v^2$ | $-76,-76,-76,-76$ |

The checker applies [integer Bernstein subdivision](../tools/verify_short_polynomial.py) to both spectral branches at both chemical-potential endpoints, with maximum depth seven. Pairing the two spectral measures as before gives the remainder $lJ+\tau R f(T/4)R$.

Each residual column decomposes into residue classes modulo four. They are orthogonal under every power of $T$. In coarse lattice units the classes are a singleton, an axial pair, three corners of a unit square, or all four corners, in the order of the table. Call the diagonal upper bound $u$, the axial absolute bound $v_1$ and the diagonal-neighbor absolute bound $v_2$ for the entries of $f(T/4)$. Keep the signed constant term on the diagonal. For degree $n\ge1$ use the absolute coefficient times the number of paths to the given endpoint divided by $4^n$. The number for $(x,y)$ is $\binom{n}{(n-x-y)/2}\binom{n}{(n-x+y)/2}$, zero for invalid lower indices. The endpoint counts hold in rotated coordinates even when magnetic shifts do not commute. Only the absolute values of the path phases are used.

The four upper bounds on the quadratic form per squared norm are
$$
 u,\quad u+v_1,\quad u+\tfrac12(v_2+\sqrt{v_2^2+8v_1^2}),\quad u+2v_1+v_2 .
$$
For the triangle, the corner connected by two axial edges and the normalized sum of the other two corners give a two-by-two block. The remaining eigenvalue is $u-v_2$. The checker compares these bounds to the table using rational arithmetic. This proves (2).

## 4. Numerical consequences for all periods

Set $W=55O+65A+70B+77X$. By (5),
$$
 W=11264h+880G+3840P_1+4192P_2-80D+
 2240t_I+4432t_L-1136\delta_Q .
$$
Using $P_1+P_2\le\min(h,2G)$, $P_2\le G$ and $t_I,t_L\le2h$ gives
$$
 W\le24608h+1232G+3840\min(h,2G).
$$
Subtract $16150h$ and divide by $d$. The maximum of the resulting two linear fractions occurs at $2G=h$, with value $25828/3<8610$. The [checkerboard limit](finite-test.md) supplies the other side of (3).

For smaller $G$, expand the triple as
$$
 t(a,b,c)=x_a h_{bc}+x_c h_{ab}+x_b[1-\cos(\Phi_a-\Phi_c)] .
$$
The mean of the last bracket is at most $4h$ for a straight path and $2h$ for a bend. Indeed the two adjacent pair errors give the first bound by telescoping. For the second use (9) and $D_x\le2(G+P_1)$, from $1-ab\le2+a+b$ in Fourier coordinates. Squaring any of these nonnegative brackets costs at most twice itself. Hence
$$
 W\le11264h+8912G+(17824\sqrt2+8864)\sqrt{Gh}.
$$
For $53G\le h$ this is below $16148h$ when $h>0$.

Finally $16G\le M+160h$ by the [lower moment estimate](short-comparison.md), so $d\le11h+M/16$. For $M\le209h$ use $W\le77M$. For $M\ge2071h$ use $43J-76M\le173376h-76M$. For $J\le950h$ use $17J-M\le16150h-M$ if $M>209h$. The rational margins in all cases prove (4).

The [Lean file](../lean/TenStep.lean) checks algebraic identities and arithmetic, with [axiom reports](../verification/TenStep.txt). The [independent site-matrix diagnostic](../tools/check_ten_step.py) checks the moments and compressed bounds on 33 finite fields with varying boundary twists. [Diagnostic output](../verification/ten-step-matrices.txt) The analytic argument above is separate from these checks. The region $209h<M<2071h$, $950h<J\le4032h$, $53G>h$ is handled by the [all-period Gram inequality](global-sos.md).
