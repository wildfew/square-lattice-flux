# A common supporting line for all uniform Hofstadter fields

Write $\nu_B$ for the spectral probability measure at the origin of the infinite nearest-neighbor square lattice with uniform plaquette angle $B$. Magnetic translations make all site measures identical. The measure is symmetric by bipartiteness and is supported in $[-4,4]$. This definition also covers irrational flux. Let $e_\rho(B)$ be the integral of the lowest fraction $\rho$ of the spectrum, taking fractional weight at a tie. Put
$$
 f_\mu(x)=\min(x-\mu,0),\qquad
 \omega_\mu(B)=\int f_\mu(x)\,d\nu_B(x),\qquad
 U_\infty=e_{1/4}(\pi/2).
$$

**Theorem.** There exists one $\mu_0\in(-1.7558800,-1.7558798)$ such that for every real $B$ and $0\le\rho\le1$,
$$
 e_\rho(B)\ \ge\ U_\infty+\mu_0(\rho-1/4)+\frac{\cos^2 B}{200}.
 \tag{1}
$$
The underlying grand-potential inequality is $\omega_{\mu_0}(B)\ge\omega_{\mu_0}(\pi/2)+\cos^2(B)/200$. At $\rho=1/4$ the only minimizing angles modulo $2\pi$ are $\pm\pi/2$. Any probability mixture of uniform phases at mean filling $1/4$ has energy density at least $U_\infty$. Equality requires the two indicated angles and local density $1/4$ almost surely. Indeed the affine terms cancel under averaging, and at either angle $\mu_0$ is strictly inside the first gap.

Earlier studies compared uniform fields at fixed density and described energy cusps at gaps. The quantitative assertion here keeps a single supporting slope while both flux and filling vary. It also yields a bound for unrestricted slowly varying fields in [the localization argument](slow-fields.md). [Hasegawa et al.](https://doi.org/10.1103/PhysRevB.41.9174) · [Tan and Thouless](https://doi.org/10.1103/PhysRevB.46.2985) · [Earlier finite sampling](../verification/quarter-bulk-screen.txt)

## 1. Exact angular moments

A walk of length $2j$ returning to the origin contributes $\exp(i k B)$ with integer signed area $k=\sum x\,\Delta y$. If its positive horizontal and vertical step counts are $u,v$, its horizontal range is at most $u$, so $|k|\le uv\le j^2/4$. Reflection interchanges $k$ and $-k$. Thus for an even polynomial $P$ the diagonal $\langle P(H_B)\rangle$ is an explicit polynomial in $c=\cos B$ by $\cos(kB)=T_k(c)$, with $T_k$ the Chebyshev polynomial of the first kind.

The [integer checker](../tools/verify_uniform_mixtures.py) counts every area for all even lengths through $N=122$. At step $j$ only sites of Manhattan distance at most $\min(j,N-j)$ are needed. A half-turn preserves area. A vertical step changes the area by $\pm x$, and horizontal steps do not change it. Counts are packed as digits of base $2^{2N+2}$, larger than $4^N$, with the origin digit at $N^2/8$ rounded down plus $N$. For $j\le N/2$ an open walk has absolute area at most $j^2/4$ by bounding horizontal and vertical step counts. Later it can be completed to length $N$ and the closing part, read backwards from the origin, has absolute area at most $(N-j)^2/4$. The combined bound $N^2/16+(N-j)^2/4$ is covered by the stated offset. No retained digit is lost in a right shift. The checker also verifies reflection and the total return count $\binom{2j}{j}^2$ at each order.

## 2. Uniform fields far from quarter flux

Write $a=-\mu$, $a_-=1.7558798$ and $a_+=1.7558800$. By symmetry $-\omega_{-a}(B)=\int (|x|-a)_+/2\,d\nu_B$. For $|c|\ge1/250$ the checker certifies a single degree-52 even polynomial
$$
 Q(x)=10^{-12}\sum_{j=0}^{26} q_j T_{2j}(x/4)
$$
with integer coefficients given by the array ENVELOPE in the source. A linear program suggested the coefficients. Verification uses only the reported integers. The following inequalities are on closed continuous intervals:
$$
 Q(x)\ge0,\qquad Q(x)\ge(x-a_-)/2\quad(0\le x\le4),
$$
$$
 \langle Q(H_B)\rangle\le0.2433499-c^2/200
 \quad(-1\le c\le-1/250\ \text{or}\ 1/250\le c\le1).
 \tag{2}
$$
For each polynomial difference substitute its affine interval coordinate on $[0,1]$. For power coefficients $p_i$ of degree $d$, the Bernstein coefficients are $\sum_{i\le j} p_i\binom ji/\binom di$. A nonnegative list proves the sign. Otherwise subdivide at the midpoint by de Casteljau's rule, clearing common positive denominators. Maximum subdivision depths for the two spectral comparisons are 3 and 14, and for the two angular intervals 1 and 3. Section 3 certifies $-\omega_{-a_+}(\pi/2)>0.2433499$. Monotonicity then gives the required grand-potential comparison for every $a\in[a_-,a_+]$ outside the small arc.

## 3. The arc near quarter flux

By conjugation take $0\le B\le\pi$. If $|c|\le1/250$ then $|B-\pi/2|<0.0041$. Use $W=H^4-8H^2+4I$ and the diagonal identity (2) of the [fixed-neighborhood proof](fixed-neighborhood.md). We give derivative and tail estimates specific to a *uniform* variation.

Use symmetric gauge. A displacement $v$ has magnetic translation factor with the multiplication law $T_v T_w=\exp(\pm i B(v\wedge w)/2)T_{v+w}$, where the sign is fixed by convention. For a finite sum of translations use the sum of the absolute values of its coefficients. This bounds the operator norm. At $\pi/2$ this sum for $W$ is four by the Chambers identity. A length-$j$ open path has scalar factor $\exp(iB k/2)$ up to orientation with $k=\sum(x\,\Delta y-y\,\Delta x)$. Combining its integer weights by endpoint and $k$ in $H^4-8H^2+4I$ gives sums of absolute weights times $|k|/2$ and $k^2/4$ equal to 128 and 176, respectively. The checker enumerates these walks directly. Hence $\|W\|$ and its coefficient sum are at most $4+128(0.0041)<23/5$ on the arc. The same gap as in that proof contains $[-12/5,-13/10]$.

For $\mu$ in this gap subinterval write the diagonal grand series as the diagonal of
$$
 \sum_{n\ge0} [a_n I+b_n(H^2-4I)]W^n .
$$
The coefficients are those of $-(\sqrt{4+\sqrt{12+z}}+\mu)/4$ and the same function divided by $\sqrt{12+z}$. On $|z|=23/2$, $|12+z|\ge1/2$ and the two analytic functions have modulus below 3. Put $h=23/5$ on the arc, or $h=4$ for derivatives evaluated at its center. For derivative orders $j=0,1,2$ a majorant on the $n$th term is
$$
 60(2h/23)^n D_n^j,\qquad D_n=4(n+1)^2+40(n+1).
 \tag{3}
$$
Indeed the coefficient sum of $H^2-4I$ is at most 12 and its first two differentiated coefficient sums are bounded by 12. Each $W$ factor has coefficient sum at most $h$, derivative sum at most $128\le40h$ and second derivative sum at most $176\le40^2h$. The phase accumulated between the at most $n+1$ displacement factors has frequency at most $8\binom{n+1}{2}$, since each displacement has length at most four. The product rule gives (3), including all mixed derivatives. This bound controls derivatives of the origin trace, independently of the representation of magnetic translations.

Truncate at $n=30$. The tail after this order is less than twice its first majorant by the successive-term ratio. Rounding of the two scalar series before expansion into powers of $H$ is bounded by the same estimate with $(2/23)^n$ replaced by $2^{-215}$, summed for $n\le30$, using the [outward dyadic recurrences](../tools/verify_flux_magnetization.py). The center first-derivative error is below $4\,10^{-9}$ and the arc second-derivative error is below $0.0016$.

For the truncated angular sum $\sum u_k\cos(kB)$, the second derivative is exactly $\sum -k^2u_k T_k(c)$. The checker expands this last polynomial and subtracts from its constant term a bound on the absolute sum of all remaining terms at $|c|\le1/250$. After errors this gives
$$
 \omega_{-a}''(B)>1/10
 \quad\text{for } a\in\{a_-,a_+,13/10,12/5\}
$$
and hence throughout their convex hull by affinity in $\mu$ in the gap. At $B=\pi/2$ the slopes for $a_-,a_+$ are respectively below $-10^{-8}$ and above $10^{-8}$, with opposite signs certified by the rational intervals. The center reward at $a_+$ exceeds $0.2433499$ after errors. The two further slopes for $a=13/10,12/5$ are respectively below $-1/20$ and above $1/20$. [Exact replay record](../verification/uniform-mixtures.txt)

There is therefore a common chemical potential $\mu_0$ in the claimed interval with zero slope at $\pi/2$. The grand excess on this arc is at least $(B-\pi/2)^2/20\ge c^2/20$. Combining with (2) and $e_\rho(B)\ge\mu_0\rho+\omega_{\mu_0}(B)$ proves (1). This $\mu_0$ also works in the fixed-neighborhood proof, where only stationarity and membership in the gap subinterval were required.

## 4. Finite squares and particle transfer between macroscopic domains

On any sufficiently large even square the best uniform quarter flux strictly beats every other **constant** plaquette angle except its conjugate. For $|c|\ge1/250$ the trace of $Q$ is exactly its infinite-lattice value for $L>52$ since there are no winding walks of the relevant lengths. The comparison uses $E_U/L^2\le U_\infty$ by twist averaging. For $|c|<1/250$ take the sign with $B$ close to $\pi/2$ after conjugation, and put $k=L^2(B-\pi/2)/(2\pi)\in\mathbb Z$. Use the endpoint slope of the favorable sign, the arc curvature just proved and the exponentially small winding error from (3) of order zero. With $N_L=\lceil(L-2)/4\rceil$ this gives
$$
 E(A)-E_U \ \ge\ \frac{\pi}{10}|k|
    +\frac{L^2}{20}(B-\pi/2)^2-200 L^2(2/5)^{N_L}.
$$
Here the bound on $W$ also holds on the finite torus by the same row estimate or by lifting the uniform field. The canonical energy is bounded using the grand potential even when the occupied count in the gap changes.

The mixture conclusion applies directly to variable densities in bulk phases. To see its spatial content, cut a torus into rectangular pieces with uniform interior plaquettes, with a total of $o(L^2)$ removed bonds, including the seams needed to unwrap the pieces. Each deletion costs at most one unit of canonical or grand energy by the two nonzero eigenvalues $\pm1$ of an edge. The grand trace on a rectangle is bounded below by its area times $\omega_{\mu_0}(B)$: extend a minimizing contraction by zero and use $0\le P\le\chi_{\rm rect}$ against the positive and negative parts of $H_B-\mu_0$. This proves the bulk comparison without assigning particle numbers to the rectangles. The next result permits continuously varying local fluxes as well.
