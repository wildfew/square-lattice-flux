# Bulk ratios and the cost of a specified wall

For periodic plaquette data on the plane let $\gamma_q=\inf_{d_q>0}\Delta_q/d_q$ with $d_q$ already averaged as in the [main text](../PAPER.md). The numerator is the excess grand potential per site at $\mu_2=0$ or at the individual supporting chemical potential in Theorem 3 or 4. All estimates use unit hopping. The three normalizations of the defect are different.

| Filling | Lower bound | Upper test |
|---|---|---|
| $1/2$ | $(9\pi-28)/(15\sqrt5\,\pi)>0.00260347$ | zero flux gives $<0.096$ |
| $1/3$ | $1/1000$ | zero flux gives $<0.010$ |
| $1/4$ | [eight-step bound](quarter-ratio.md) $0.0011$ | detuned checkerboard gives $<0.003609122$ |

The lower bounds are proved in the [half](half.md), [third](third.md) and [quarter](quarter-ratio.md) appendices. The upper tests compare the reference with particular competitors. They leave room for improvements at all three fillings.

## Half filling

For any bipartite plane field, the magnitude of the grand potential is $\tau|H|/2\le\sqrt{\tau H^2}/2=1$. At zero flux the dispersion is $2\cos x+2\cos y$. Its mean absolute value is $16/\pi^2$ since $x=u+v,\ y=u-v$ takes uniform torus measure to uniform torus measure and the dispersion becomes $4\cos u\cos v$. Here $d_2=2$. Thus $\gamma_2\le(1-8/\pi^2)/2<0.096$ using $\pi<22/7$.

## One third

Set $a=-\mu_3$, $a_-=1.30170167$, $a_+=1.30170168$. At zero flux $d_3=9/2$. By spectral symmetry, the magnitude of the zero-field grand potential is $B=\langle(2\cos x+2\cos y-a)_+\rangle$. The reference magnitude is $U=(\langle y(2\cos x+2\cos v)\rangle-a)/3$ where $y(t)$ is the largest root of $y^3-6y=t$. Consequently $\gamma_3\le2(U-B)/9$.

For $U$, write $y(t)=\sqrt6\sum c_j t^j$ and use only its even coefficients. The [differential equation](third.md) gives $c_0=1$ and
$$
 c_{j+2}=\frac{9j^2-1}{288(j+2)(j+1)}c_j.
$$
All even terms of positive degree are negative. Truncate after degree 20, replace each even moment by $\binom j{j/2}^2$, use an upper rational enclosure of $\sqrt6$ and subtract $a_-$ before dividing by three. This bounds $U$ from above.

For $B$, divide each angle into $M=128$ equal cells centered at $2\pi j/M$. The conditional mean of $\cos x$ is $\cos(2\pi j/M)\operatorname{sinc}(\pi/M)$, where $\operatorname{sinc}(t)=\sin(t)/t$. Apply Jensen's inequality for the positive part on each square. Put $p=22/7$ and $s=1-p^2/(6M^2)$. Obtain rational lower bounds $l_j$ for the central cosines by reflection to $0\le j\le M/2$, taking $-1$ at $M/2$. For smaller $j$, $2pj/M<3.14<\pi$, so the degree-34 cosine Taylor sum there is a lower bound by monotonicity and the alternating tail. Round it down to a multiple of $10^{-12}$. Then
$$
 B\ \ge\ M^{-2}\sum_{j,k=0}^{M-1}\big(2s(l_j+l_k)-a_+\big)_+ .
$$
Only positive summands require comparison of the sinc factors, and for those $l_j+l_k>0$. The [rational calculation](../tools/third_flat_test.py) gives $U\le0.376280789$ and $B\ge0.331852443$, sufficient for the stated bound. A small cell average of the *canonical* energy would not justify this upper test at the prescribed chemical potential.

## One quarter

The [pure checkerboard test](finite-test.md) has a limiting ratio $\chi$ strictly between $0.0037414437$ and $0.0037414440$. [Theorem 11](quarter-ratio.md) proves that this is both the exact pure-checkerboard infimum and the exact infinitesimal threshold over all wave vectors. A simultaneous shift of the mean field lowers the ratio. A separate finite-amplitude test gives the strict global upper bound in the table. The unrestricted sharp constant is unknown.

For a sharp sign field the extensive defect is exactly the number of unlike neighboring pairs. The [straight-wall limit](straight-walls.md) fixes two such interfaces and the particle count, giving $0.04843735<\sigma_{\rm wall}<0.04843767$ per unit length. In that calculation the chemical potential is optimized over the closed first gap after taking the grand excess limit. Both the class of fields and the thermodynamic constraint matter. In particular the line tension cannot be substituted for the bulk infimum.

For an exactly attained bulk ratio, the [competing rotor model](local.md) has $\gamma=1-2\lambda$. The equality patterns include stripes with arbitrarily large separation.
