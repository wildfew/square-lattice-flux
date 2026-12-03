# A finite angular radius and the exact charge of the lower spectral island

The following result enlarges the input radius in the [fixed-neighborhood theorem](fixed-neighborhood.md) by more than 21 orders of magnitude. No restriction on either twist, the total principal flux or the individual bonds is imposed.

**Theorem.** On an even square with $L\ge12$, after conjugation if necessary write the plaquette angles as $\pi/2+u_p$, $|u_p|\le1/50$. Put $V=L^2$, $N=V/4$ and $k=\sum_p u_p/(2\pi)\in\mathbb Z$. Then
$$
 \operatorname{rank}1_{\{H<-2\}}=N+k,
 \qquad E(A)-E_U\ge
 0.14|k|+10^{-3}Vh+10^{-5}VG-V\xi_L .
 \tag{1}
$$
Here $h,G,\xi_L$ are defined in the [four-step trace inequality](coarse-trace.md). In particular for $L=2m$ with sufficiently large odd $m$ and $r=5-\sqrt{24}$,
$$
 \min_{d_\Phi(A)\le 1/50}E(A)=E_2(L),\qquad
 E(A)\ge E_U-708526080\,r^m\quad(d_\Phi(A)\le1/50).
 \tag{2}
$$
Every minimizer in this set has a two-periodic bond gauge and the distance bound $\eta\le126976\,r^{(m-1)/2}/((m-1)/2)$. The leading gain is the same as in the [entire two-periodic class](global-cell.md). At the boundary $d_\Phi=1/50$ the energy is at least $E_U+3\times10^{-9}$ eventually. The onset for the sharp bound is asymptotic.

## The gap on the whole interval

Let $W=H^4-8H^2+4I$. Around any site choose a relative axial gauge with zero horizontal phases and vertical increments given by the signed row sums starting at the central column. For an open walk the net excess phase is a linear combination of $u_p$. The sum of absolute integer coefficients over all walks of length four is 200 and that for length two is 4, as verified by the [walk enumeration](../tools/verify_coarse_trace.py). The sum of absolute entries of the uniform row of $W$ is four. Thus
$$
 \|W\|\le4+232/50=8.64,\qquad
 (H^2-4I)^2\ge3.36 I .
$$
This works on the plane and the finite torus, with separate local gauges for individual rows. In particular all eigenvalues below $-2$ are below $-2.4$, and those above $-2$ exceed $-1.5$. The interval also contains the [common supporting slope](uniform-mixtures.md).

## An elementary gap count

For a constant flux $2\pi x$ on the plane let $n(x)$ be the diagonal of the projection below $-2$. It is continuously differentiable on the interval under consideration. Indeed the even part of the projection is
$$
 \frac14\big[I+(H^2-4I)(12+W)^{-1/2}\big],
$$
and the odd part has zero diagonal. Expand the square root inverse on the disk of radius 11 in the variable $W$. The term of index $j$ has diagonal a trigonometric polynomial in the flux of degree at most $(4j+2)^2/16$. To justify differentiation **on this interval**, one can use the local complex-gauge argument of the fixed-neighborhood proof. Each contributing walk lies in a square of radius $4j+2$. For a complex change of the flux by at most $1/(8192(4j+2))$, the local axial increment has modulus at most $1/8192$ per bond. Extend the increment by zero outside the square. The norm of $W$ increases by less than one by telescoping its powers. Cauchy's derivative estimate thus gives a summable bound proportional to $(4j+2)(9.64/11)^j$. Converting from angle to $x$ costs only a factor $2\pi$.

When $x=p/q$, the $q$-site Bloch matrices all have the same integer rank below the common gap by continuity in their two momenta. Hence $qn(p/q)$ is an integer, also for unreduced fractions. At every interior point the derivative $n'(x)$ is a limit of integers
$$
 q\big[n((j+1)/q)-n(j/q)\big],\qquad j=\lfloor qx\rfloor.
$$
It is therefore constant and integral on this connected interval. At the center $n(1/4)=1/4$. To determine the slope, subtract the grand-potential derivatives at $\mu=-12/5$ and $-13/10$ **at the center**, where both chemical potentials are in the gap. Their difference is $(11/10)n'(1/4)/(2\pi)$, between 0.174 and 0.176 by the [center calculation](../verification/uniform-mixtures.txt). This gives $n'=1$, so $n(x)=x$ throughout. The integer-slope phenomenon is the Hofstadter gap label. [Background on Wannier diagrams and gap labelling](https://arxiv.org/abs/1810.05623)

For constant admissible flux on the torus, the finite rank is independent of twists by the gap. Averaging over the twists identifies the rank per site with $n(x)$ by Bloch decomposition of the periodic lift. Next join any allowed field to its constant mean by interpolating the deviations with this fixed mean. Their differences have sum zero, so periodic link increments realizing the interpolation exist by row integration. The gap stays open. This gives the claimed rank $N+k$. In particular the wrong count in the grand trace costs at least $0.4 |k|$ in the canonical energy at chemical potential $-2$.

## Absorbing the mean cosine

Write $\bar u=2\pi k/V$ and $q(u)=u-\sin u$. Then $C=\langle q(u)\rangle-\bar u$. Put $d=1/50$ and $s=\sin(d)/d>0.99$. For each neighboring pair $u,v$ use the oddness of $q$ and $q'(w)\le w^2/2$ on the interval from $-v$ to $u$:
$$
 \left|\frac{q(u)+q(v)}2\right|
 \le\frac d2\sqrt{u^2+v^2}\left|\frac{u+v}{2}\right|.
$$
The pair average of $u^2+v^2$ is at most $2G/s^2$ and that of $((u+v)/2)^2$ is at most $h/(2s^2)$. Thus
$$
 \alpha|\langle q(u)\rangle|\le\frac{0.04d}{2s^2}\sqrt{Gh}
 \le 0.002h+0.00003G .
$$
Use the grand version of the four-step inequality, the extra canonical cost and $0.4-2\pi\alpha>0.14$. This proves (1). For a competitive field the sum of the squared sines of all deviations tends to zero exponentially. Its maximum angular deviation thus eventually enters the original fixed neighborhood. Conversely every minimizing two-periodic gauge is eventually admissible. This proves (2) and the claimed rigidity. A boundary plaquette contributes at least $10^{-5}\sin^2(1/50)>3.9\times10^{-9}$ before the winding error.

## A bulk version at the stationary chemical potential

In the plane limit the coefficient in the four-step bound satisfies
$$
 \alpha=(2+\mu_0)/(2\pi).
$$
Indeed apply the grand inequality at $-2$ to constant nearby rational fields on increasing compatible tori and pass to the plane by twist averaging. The inequality is tight at the center, and $-\alpha\cos(\pi/2+u)=\alpha\sin u$. Differentiability identifies the derivative with $\alpha$. The derivative at $\mu_0$ vanishes, and the gap count just proved gives the difference of the two derivatives. This also explains the nonzero mean-cosine term in the unrestricted inequality.

For any periodic pattern of the $u_p$ within this radius, the density below the gap is $1/4+\bar u/(2\pi)$. For rational mean flux this follows by periodic repetition on compatible even tori, the interpolation and twist average above. Approximate any other mean by uniformly shrinking the deviations slightly towards zero and shifting by a vanishing constant so as to remain in the interval with rational mean. The uniformly convergent local projection series passes to the limit. The plane grand trace is equally continuous. At $\mu_0$ the linear term therefore cancels **exactly** and
$$
 \omega_{\mu_0}(A)-\omega_{\mu_0}(\pi/2)
 \ \ge\ 10^{-3}h+10^{-5}G
 \ \ge\ 9\times10^{-6}\langle u^2\rangle .
 \tag{3}
$$
This estimate applies to the infinite-plane extensions of regions with holes in the [localization argument](slow-fields.md).
