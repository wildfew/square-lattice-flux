# Quantitative stability of the half-filled flux phase without a spectral gap

[Parent manuscript](../PAPER.md) · [Reproduction record](../VERIFICATION.md)

## Abstract

For free fermions hopping with unit moduli on an even square-lattice torus, we bound the half-filled energy above the optimal $\pi$-flux field by a positive constant times the sum of $1+\cos\Phi$ over all plaquettes. The constant $(9\pi-28)/(15\sqrt5\,\pi)>1/400$ is independent of the lengths and all boundary phases. We also determine the minimizing cycle holonomies. The proof uses a determinant reflection inequality at each positive imaginary frequency. A quantitative estimate on the two boundary resolvents at a cut of maximal defect survives the passage from a single reflection to the full lattice. Integrating only the high frequencies gives the stated bound even though the infinite reference system has Dirac points. The argument covers anisotropic hypercubic tori, arbitrary finite-rank unitary links, and the grand potential at positive temperature.

## 1. The statement in two dimensions

Let $H_{xy}=e^{iA_{xy}}$ on nearest neighbors of an $M\times N$ torus, with $H_{yx}=\overline{H_{xy}}$ and all other entries zero. Both lengths are even and at least four. Write $V=MN$, $e^{i\Phi_f}$ for the ordered product around a face and $E(H)$ for the sum of the lowest $V/2$ eigenvalues. Define
$$
 d_2=V^{-1}\sum_f(1+\cos\Phi_f),\qquad
 c_0=\frac{9\pi-28}{15\sqrt5\,\pi}=0.0026034744\ldots .
$$
Let $H_\pi$ have plaquette products $-1$ and straight cycle products $(-1)^{M/2-1}$ and $(-1)^{N/2-1}$ in the two directions. These are products of the **actual links**, so they do not depend on a convention for measuring twists relative to a background.

**Theorem 8 (half-filled stability).** For every choice of link phases, including both boundary twists,
$$
 \boxed{ E(H)-E(H_\pi)\ \ge\ c_0 Vd_2\ \ge\ Vd_2/400 .} \tag{1}
$$
The only minimizers are the gauge transforms of $H_\pi$. The optimum over constant $\pi$ flux with free twists therefore equals the unrestricted optimum. For periodic plaquette data on the plane, including irrational mean flux, the energy per site satisfies
$$
 \boxed{\Delta_2=\tau\min(H,0)-\tau\min(H_\pi,0)
           \ \ge\ c_0\langle1+\cos\Phi_f\rangle .} \tag{2}
$$
Here $\tau$ is the spatially averaged diagonal. In the periodic class only the constant $\pi$ field attains the reference energy.

To use exactly the defect of [Theorem 1](local.md) take the single well $S=\{-1\}$. Its onsite term has mean $2d_2$ and each positive coordinate direction adds at most $8d_2$ by $|z-w|^2\le2|z+1|^2+2|w+1|^2$. Thus $2d_2\le\langle D\rangle\le18d_2$, and (2) also gives $\Delta_2\ge\langle D\rangle/7200$. Equivalently, if $\theta_f\in[-\pi,\pi]$ is the angular error from $\pi$, then $1+\cos\Phi_f=2\sin^2(\theta_f/2)\ge2\theta_f^2/\pi^2$.

At $\pi$ flux the two bands are $\pm2\sqrt{\cos^2 k_x+\cos^2 k_y}$. A fixed interval about zero has positive mass at the reference state itself, where $d_2=0$. Consequently the relative spectral mass assumption of [Theorem 2](spectral.md) fails. Our replacement is a positive family of determinant deficits indexed by frequency. The bottom of the frequency integral can be discarded for a lower bound. This avoids approximating the occupied projector near the Dirac points.

### Background and scope

Lieb proved optimality at half filling by reflection positivity and also discussed $SU(2)$ links. Macris and Nachtergaele gave a reflection argument for canonical circuits of more general graphs. Lieb and Loss studied determinant optimization on planar graphs. [Lieb](https://arxiv.org/abs/cond-mat/9410025) · [Macris and Nachtergaele](https://arxiv.org/abs/cond-mat/9604043) · [Lieb and Loss](https://arxiv.org/abs/cond-mat/9209031)

Goller and Porta obtained an extensive defect cost for discrete $\mathbb Z_2$ fluxes by a chessboard estimate. Here we bound the free-fermion energy for continuous link variables, so the comparison includes phase errors of arbitrarily small magnitude. [Goller and Porta, Proposition 3.11](https://arxiv.org/abs/2501.10065)

## 2. A frequency-resolved theorem

We prove the bound directly for matrix-valued hopping. Let the sites form a $d$-dimensional rectangular torus, $d\ge2$, with lengths $L_j=2m_j\ge4$. At each site there are $r$ internal components. The positive coordinate links are $a_j U_{x,j}$ with constant $a_j>0$ and arbitrary $U_{x,j}\in U(r)$. The reverse links are their adjoints. All traces and Frobenius norms in this appendix are unnormalized except for the plane trace in (2). Set
$$
 \begin{aligned}
 W_{x,jk}&=U_{x,j}U_{x+e_j,k}U_{x+e_k,j}^*U_{x,k}^*,\\
 \mathcal D(H)&=\sum_x\sum_{j<k}a_j^2a_k^2
                 \left(r+\Re\operatorname{Tr}W_{x,jk}\right),\\
 \Omega&=\max_j\sum_{k\ne j}a_k
        =\sum_j a_j-\min_j a_j .
 \end{aligned} \tag{3}
$$
Each parenthesis is $\|I+W\|_F^2/2$, independent of basepoint and orientation. In particular $\Omega\ge a_j$ for every $j$. Let $H_\pi$ denote the same hoppings with every $W=-I$ and straight cycle products $(-1)^{m_j-1}I$. An explicit choice, numbering sites from zero, is
$$
 U^\pi_{x,j}=(-1)^{\,\sum_{k<j}x_k+(m_j-1){\bf1}_{x_j=L_j-1}}I .
$$

For $t>0$ define
$$
 \ell_t(H)=\log|\det(tI+iH)|,\qquad
 b_\Omega(t)=\frac{2}{t^4}
 \left(\frac{(t^2-5\Omega^2)_+}{t^2+5\Omega^2}\right)^2 .
$$

**Theorem 9 (determinant deficit).** Simultaneously for all $t>0$,
$$
 \ell_t(H_\pi)-\ell_t(H)\ge b_\Omega(t)\mathcal D(H). \tag{4}
$$
In particular at half filling
$$
 E(H)-E(H_\pi)\ge \frac{c_0}{\Omega^3}\mathcal D(H). \tag{5}
$$
There is exactly one minimizing gauge class. The constants do not depend on the number of internal components or any side length.

We prove (4) in three steps. First we measure the loss in a single reflection. Then we lower bound that loss at a suitable cut. Finally we maximize a functional including the proposed cost of the defects. The last step makes the estimate extensive.

## 3. The exact loss in one reflection

Fix an axis $j$, write $L_j=2m$ and $a=a_j$. Cut between layers $c,c+1$ and between layers $c+m,c+m+1$, with indices modulo $2m$. This pair of cuts partitions the torus into two slabs of $m$ layers. The crossing edges form a matching, since $m\ge2$. Independent unitary changes of basis at their endpoints put all crossing links equal to $aI$. Order each half by reflection into the other. With $P$ the orthogonal projection onto the union of the two boundary layers of a half, the three matrices of interest are
$$
 H=\begin{pmatrix}A&aP\\aP&B\end{pmatrix},\qquad
 H_L=\begin{pmatrix}A&aP\\aP&-A\end{pmatrix},\qquad
 H_R=\begin{pmatrix}-B&aP\\aP&B\end{pmatrix}. \tag{6}
$$
Each reflected field is admissible. Every face crossing a cut now has product $-I$ because its two transverse links differ by a minus sign in reflected coordinates. An interior face retains its defect on reflection, since four signs cancel and reversing orientation preserves the real trace. If $\mathcal D_c$ sums the defects in (3) on faces crossing **either** cut, exactly once, we obtain
$$
 \frac{\mathcal D(H_L)+\mathcal D(H_R)}2=\mathcal D(H)-\mathcal D_c . \tag{7}
$$

With compressed matrices acting on $\operatorname{ran}P$, put
$$
 X=aP(tI+iA)^{-1}P,\qquad Y=aP(tI-iB)^{-1}P.
$$
The Schur determinant formula gives a factor $\det(I+Y^*X)$ for the crossing links after removing the two half determinants. For $H_L,H_R$ the analogous factors are $\det(I+X^*X)$ and $\det(I+Y^*Y)$. The half determinants cancel in the reflection difference. Thus
$$
 \begin{aligned}
 J_c&=\tfrac12[\ell_t(H_L)+\ell_t(H_R)]-\ell_t(H)\\
 &=\tfrac12\log\det(I+X^*X)+\tfrac12\log\det(I+Y^*Y)-\log|\det(I+Y^*X)| .
 \end{aligned}
$$

Consider the isometry $Q_X=\begin{pmatrix}I\\ X\end{pmatrix}(I+X^*X)^{-1/2}$, where the two blocks in the column are $I$ and $X$. Define $Q_Y$ in the same way and take the complementary isometry $Q_Y^\perp=\begin{pmatrix}-Y^*\\ I\end{pmatrix}(I+YY^*)^{-1/2}$. With
$$
 Z=(Q_Y^\perp)^*Q_X=(I+YY^*)^{-1/2}(X-Y)(I+X^*X)^{-1/2},
$$
we get $(Q_Y^*Q_X)^*(Q_Y^*Q_X)=I-Z^*Z$. The determinant never vanishes since $t>0$. Using $-\log(1-u)\ge u$ on $[0,1)$ and $\|X\|,\|Y\|\le a/t$ yields
$$
 \boxed{J_c=-\tfrac12\log\det(I-Z^*Z)
 \ \ge\ \tfrac12\|Z\|_F^2
 \ \ge\ \frac{\|X-Y\|_F^2}{2(1+a^2/t^2)^2}.} \tag{8}
$$
In particular every frequency has nonnegative reflection loss and equality forces $X=Y$. This identity uses adjoints in the order shown and needs no commutation of the link matrices.

## 4. Recovering the plaquettes from the two boundary resolvents

Let $D_j(k)$ denote the contribution of faces spanning the normal step from layer $k$ to $k+1$ and any one transverse direction, including the weights in (3). Then $\mathcal D_c=D_j(c)+D_j(c+m)$. Choose $c$ maximizing this sum among the parallel pairs. We claim
$$
 J_c\ge b_\Omega(t)\mathcal D_c. \tag{9}
$$
By (8) we only need to consider $t\ge\sqrt5\,\Omega$.

### 4.1. Layer mismatch

Treat the two boundary ends separately. For the end at $k=c$ or $c+m$, keep the gauge fixed on the two adjacent layers at this seam. Make every normal link inside both open halves $aI$ by marching inward from this end. This may change the gauge at the remote end. The compressed diagonal block of the half resolvent at the chosen end is unchanged. We only use these two diagonal blocks, so we may make different gauge choices for the two calculations.

At depth $h=0,\ldots,m-1$ the two layers are $k-h$ and $k+1+h$. Let $V_{h,-},V_{h,+}$ denote their transverse Hamiltonians in this gauge. Use the direct sum over the two choices of $k$ when taking the norm
$$
 \eta_h=\left(\sum_{k=c,c+m}
     \|V_{h,-}+V_{h,+}\|_F^2\right)^{1/2}.
$$
Each $\|V_{h,\pm}\|\le2\Omega$ by the triangle inequality for the coordinate shifts. On adjacent layers with a trivialized normal link, a transverse bond pair $U,V$ contributes
$$
 2a_l^2\|U+V\|_F^2=4a_l^2(r+\Re\operatorname{Tr}UV^*)
$$
to the squared Frobenius norm of the sum of the layer Hamiltonians. The factor two counts the forward and reverse block. Hence
$$
 a^2\eta_0^2=4\mathcal D_c,\qquad
 \eta_h\le(2h+1)\eta_0. \tag{10}
$$
For the second assertion, in the gauge starting at each seam use the alternating telescoping sum
$$
 V_{k-h}+V_{k+1+h}
 =\sum_{l=-h}^h(-1)^{l+h}(V_{k+l}+V_{k+l+1}).
$$
Every pair on the right lies on a trivialized normal step, including the central step. In the direct sum over both ends its norm is $2\sqrt{D_j(c+l)+D_j(c+m+l)}/a\le\eta_0$ by the choice of $c$. This argument compares norms of pairs in their own gauges, without identifying the two remote gauges. There is no factor proportional to the system length.

### 4.2. A continued fraction and its remainder

Starting at the remote end with $G_{m,\pm}=0$, define for each chosen seam
$$
 G_{h,\pm}=(tI+iV_{h,\pm}+a^2G_{h+1,\pm})^{-1}.
$$
Schur complementation of the open block tridiagonal matrix identifies $G_{h,\pm}$ as the first diagonal resolvent block of the remaining slab. In particular $\|G_{h,\pm}\|\le1/t$. Let
$$
 R_h=\left(\sum_{k=c,c+m}\|G_{h,-}-G_{h,+}^*\|_F^2\right)^{1/2}.
$$
At the opposite end the two halves trade names. The Frobenius norm is unchanged on swapping the pair and taking adjoints. Consequently $\|X-Y\|_F\ge aR_0$.

By the difference formula for inverses,
$$
 R_h\le t^{-2}(\eta_h+a^2R_{h+1}).
$$
For the reverse estimate at $h=0$ the same difference of inverses has norm at least $\eta_0-a^2R_1$. Since
$$
 \|G_{0,\pm}^{-1}\|\le\sqrt{t^2+4\Omega^2}+a^2/t\le t(1+3s),
 \qquad s=\Omega^2/t^2,
$$
we get
$$
 t^2(1+3s)^2 R_0\ge \eta_0-a^2 R_1,\qquad
 a^2R_1\le\eta_0\sum_{h\ge1}(2h+1)s^h
 =\eta_0\frac{s(3-s)}{(1-s)^2}. \tag{11}
$$
The first inequality uses the two outside factors in $G_{0,-}^{-1}(G_{0,+}^*-G_{0,-})(G_{0,+}^*)^{-1}$. The second uses (10) and the finite recursion, extended by a positive series.

Combining (8), (10) and (11) yields, for $0\le s\le1/5$,
$$
 J_c\ge\frac{2\mathcal D_c}{t^4}
 \left(\frac{1-5s+2s^2}{(1-s)^2(1+s)(1+3s)^2}\right)^2 .
$$
The fraction is at least $(1-5s)/(1+5s)$. Indeed after clearing the denominators the difference of the numerators is
$$
 s^3(34-67s-24s^2+45s^3)\ge0 .
$$
This proves (9).

## 5. From a single cut to the total deficit

For fixed $t>0$ and **any real** $\lambda<b_\Omega(t)$ maximize
$$
 \mathcal F(H)=\ell_t(H)+\lambda\mathcal D(H)
$$
over the compact product of unitary groups. If a maximizer has positive defect, choose a direction containing a defective face and a parallel cut pair of maximal defect in that direction. Equations (7) and (9) imply
$$
 \tfrac12[\mathcal F(H_L)+\mathcal F(H_R)]-\mathcal F(H)
 =J_c-\lambda\mathcal D_c
 \ \ge\ (b_\Omega(t)-\lambda)\mathcal D_c>0,
$$
a contradiction. Hence a maximizer has every plaquette equal to $-I$. This argument also covers $b_\Omega(t)=0$ by taking $\lambda<0$.

To identify its cycles, reflect this zero-defect maximizer along each axis in turn. Both reflected configurations still have zero defect by (7), and they are both maximizers by (8). Reflection along $j$ fixes all straight $j$ cycles to $(-1)^{m_j-1}I$. The $m_j-1$ internal steps of one half are retraced with adjoints and a minus sign per step on the other half, with identity crossings. Previously fixed cycles in every transverse direction are preserved. They are copied inside each half, and their even length cancels all minus signs. Thus a maximizer with the advertised plaquettes and cycles exists.

Any such field is gauge equivalent to the explicit $H_\pi$ in §2. Dividing each unitary link by its scalar reference sign gives a flat unitary connection with identity products along the generators. Parallel transport from one basepoint is path independent, providing the gauge. We have shown $\ell_t(H)+\lambda\mathcal D(H)\le\ell_t(H_\pi)$ for every $\lambda<b_\Omega(t)$. Passing to the endpoint proves (4). The use of the penalized maximum is crucial. Simply taking one reflection of an arbitrary input would only pay for the faces along that cut.

## 6. Integrating the bound and determining all minimizers

Bipartiteness gives $E(H)=-\tfrac12\operatorname{Tr}|H|$, also with zero modes. For real $x$,
$$
 \int_0^\infty\log(1+x^2/t^2)\,dt=\pi|x|,
$$
by scaling and integration by parts. Each eigenvalue contributes $\tfrac12\log(1+x^2/t^2)$ to $\ell_t$ after removal of the common $\log t$. Therefore
$$
 E(H)-E(H_\pi)=\frac1\pi\int_0^\infty
 [\ell_t(H_\pi)-\ell_t(H)]\,dt.
$$
The singularity at zero is integrable in finite volume, regardless of the number of zero modes. The integrand is nonnegative by (4). Keeping $t\ge\sqrt5\,\Omega$ and substituting $u=\sqrt5\,\Omega/t$ gives
$$
 \frac1\pi\int_0^\infty b_\Omega(t)\,dt
 =\frac{2}{5\sqrt5\,\pi\Omega^3}
 \int_0^1 u^2\left(\frac{1-u^2}{1+u^2}\right)^2du
 =\frac{9\pi-28}{15\sqrt5\,\pi\Omega^3}.
$$
For the last integral a primitive is $u^3/3-4u-2u/(1+u^2)+6\arctan u$. Its endpoint value is $3\pi/2-14/3$. The elementary bounds $\pi>223/71$ and $\sqrt5<9/4$ give $c_0>1/400$. This proves (5) and its scalar square-lattice specialization (1).

**Uniqueness.** If $E(H)=E(H_\pi)$, then $\mathcal D=0$ and the continuous nonnegative frequency deficit vanishes at every $t>0$. For each cut, (4) also bounds both children by the same reference value. Thus $J_c=0$, so $X=Y$ by (8). Compare the off-diagonal block from one boundary layer to the other as $t\to\infty$. Its first possible term in $P(tI+iA)^{-1}P$ has order $t^{-m}$ and equals $(-i)^{m-1}a^{m-1}$ times the straight internal transport in the left half, after removing $t^{-m}$. The unique shortest path consists of $m-1$ normal steps. The corresponding coefficient on the other side in $P(tI-iB)^{-1}P$ has factor $i^{m-1}a^{m-1}$. Equality makes the two internal transports differ by $(-1)^{m-1}$. Closing them with the two identity crossings, reversing the second path, gives the required central cycle product. Applying this to every direction and using the flat-connection argument proves uniqueness up to gauge. The argument requires equality only at an unbounded sequence of frequencies.

**Plane limit.** For periodic scalar face data choose arbitrarily large even boxes whose sides are common multiples of the periods. Restrict the plane links to the box and add arbitrary wrap links. Changing or removing these boundary links changes the total negative energy by $O(|\partial\Lambda|)$, by the variational formula for $\operatorname{Tr}\min(H,0)$ and the trace norm. The change in total face penalty has the same order. The open-box trace per site converges to $\tau\min(H,0)$ by uniform polynomial approximation on $[-4,4]$ and finite propagation. The diagonal of each polynomial is a sum of contractible closed-walk phases, periodic even when the links themselves have no periodic gauge. The uniform finite reference has the same limit as its open restriction. Equation (2) follows. In the plane the spectral symmetry makes this the half-filled energy, filling zero modes as needed. This reasoning also gives the corresponding limit inferior inequality on growing boxes with arbitrary fields and boundary-to-volume ratio tending to zero. A set of defects of zero density need not change a limiting density.

## 7. Positive temperature and other spectral functions

For inverse temperature $\beta>0$ let $\mathcal G_\beta(H)=-\beta^{-1}\operatorname{Tr}\log(I+e^{-\beta H})$ at chemical potential zero. This is the grand potential, with expected half filling. Put $t_l=(2l+1)\pi/\beta$ for $l\ge0$. The product for $\cosh(\beta x/2)$ and $\operatorname{Tr}H=0$ give
$$
 \mathcal G_\beta(H)-\mathcal G_\beta(H_\pi)
 =\frac2\beta\sum_{l\ge0}[\ell_{t_l}(H_\pi)-\ell_{t_l}(H)]
 \ \ge\ \mathcal D(H)\frac2\beta\sum_{l\ge0}b_\Omega(t_l)>0
$$
whenever $\mathcal D(H)>0$. The bound holds with a non-strict sign for zero defect, and equality of the two grand potentials forces the canonical cycles by the unbounded-frequency argument. As $\beta\downarrow0$ the coefficient on the right is $\beta^3/24+O(\Omega^2\beta^5)$, using $\sum_{l\ge0}(2l+1)^{-4}=\pi^4/96$.

There is a useful normalization check. When every side is at least six, length-four closed walks are either backtracking or oriented unit squares. The eight rooted oriented visits per face give $\operatorname{Tr}H^4-\operatorname{Tr}H_\pi^4=8\mathcal D(H)$. The second moments agree. Hence the leading large-$t$ determinant deficit for a fixed field is exactly $2\mathcal D(H)/t^4$, and the leading high-temperature cost is $\beta^3\mathcal D(H)/24$. The kernel (4) retains this coefficient. Length-four winding cycles explain the side restriction on this check. The bound (4) itself includes sides of four.

For $0<p<2$ the same result gives a family of moment inequalities,
$$
 \operatorname{Tr}|H_\pi|^p-\operatorname{Tr}|H|^p
 \ \ge\ \frac{2p\sin(\pi p/2)}{\pi}\,
 \mathcal D(H)\int_0^\infty t^{p-1} b_\Omega(t)\,dt .
$$
Indeed integration by parts gives $\int_0^\infty t^{p-1}\log(1+x^2/t^2)\,dt=\pi|x|^p/(p\sin(\pi p/2))$. At $p=1$ the moment difference is twice the half-filled energy difference. These consequences illustrate what a pointwise frequency inequality adds to a comparison at one filling.

## 8. Reproduction

The exact arithmetic checks and Lean identities cover the scalar kernel and the algebra of the reflection step. Dense matrix comparisons test the cut formula and cycle conventions for scalar and matrix-valued fields. [Verification record](../VERIFICATION.md) · [Exact arithmetic](../tools/verify_half.py) · [Lean identities](../lean/HalfFlux.lean) · [Dense matrix comparisons](../verification/half-sites.txt)
