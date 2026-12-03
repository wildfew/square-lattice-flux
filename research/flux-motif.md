# Four independent plaquette angles and a bound on two-step variations

Use the [short comparison](short-comparison.md) at the common chemical potential. Let $z_x=e^{i\Phi_x}$ denote a face phase. Define
$$
 D_2=\frac1V\sum_x\sum_{i=1}^2|z_{x+2e_i}-z_x|^2,\qquad d=G+h .
$$
Only in this note $V$ also denotes the number of faces in a period. Either period may be enlarged. No unit-product condition on an individual four-face motif is assumed.

**Theorem.** For every periodic plane pattern of plaquette angles,
$$
 \omega_{\mu_0}(A)-\omega_{\mu_0}(\pi/2)
 \ \ge\ \frac{16150h-\mathcal P}{10^6}
 \ \ge\ 0.0005\,d-83000D_2. \tag{1}
$$
In particular every two-by-two plaquette pattern, even one of irrational mean flux, has grand excess at least $d/2000$. This also supports every filling via the canonical variational inequality. Equality of the grand potential with the uniform reference forces one of the two uniform quarter-flux orientations. Such an unrestricted plaquette motif can require arbitrarily large magnetic cells, and at irrational mean it has no periodic bond realization.

For the original torus problem, $D_2\le5\cdot10^{-9}d$ implies a plane excess of at least $0.000085d$. By the [finite-size transfer](grand-reduction.md) and the [enlarged plaquette neighborhood](finite-radius.md), on $L=2m$ with sufficiently large odd $m$,
$$
 \min_{D_2\le5\cdot10^{-9}d} E(A)=E_2(L),\qquad
 E(A)\ge E_U-708526080(5-\sqrt{24})^m
$$
throughout this set. Every minimizer there has a two-periodic bond gauge and is exponentially close to the uniform family. All two-periodic bonds are admissible because $D_2=0$. The criterion also allows rare, large local changes if the squared mean budget holds. It is independent of the maximum-jump condition in the earlier [localization argument](slow-fields.md).

## 1. The four-angle polynomial

For a motif $(\phi_{00},\phi_{01},\phi_{10},\phi_{11})$, repeated on the plane, set $F=16150h-\mathcal P-500d$. The [exact computation](../tools/verify_flux_motif.py) writes it as a sum of real terms $c_k\cos(k\cdot\phi)$ with 7,025 nonzero indices, $|k_i|\le12$, and common denominator 3,276,800. Here and below all numerical constants used to decide inequalities are rational. [Replay record](../verification/flux-motif.txt)

To generate the coefficients, expand the formal polynomial
$$
 P((X-8)/8,Y/4)\big[(X-4)^2-12-Y\big]^2=\sum_{ij}a_{ij}X^i Y^j ,
 \qquad P(u,v)=\sum_{ji}w_{ji}u^iv^j/100 .
$$
Then $\mathcal P=\sum a_{ij}\tau(H^{2i}T^j)$. This use of commuting symbols follows from the **two spectral marginals with their joint overlap weights**, as proved in the short comparison. It does not commute $T$ past $H$ in an operator identity. For each monomial first take $j$ straight four-step translations and then $2i$ ordinary steps. In axial gauge an upward step at abscissa $x$ contributes the signed row of faces between columns zero and $x$. A vertical four-step shift uses each of the two row parities twice. Keep the endpoint and the four signed winding counts. Only returns contribute. Averaging over all four translations gives the required trace. A turn through angle $\pi$ preserves winding signs, while reversal conjugates phases. Adding $15650h-500G$ to the negative of this sum gives $F$.

## 2. Continuous certification on the four-dimensional torus

At the point $(\pi/2,\ldots,\pi/2)$ the value and gradient of $F$ vanish exactly. The checker applies the Hessian to the four orthogonal sign vectors $(1,a,b,ab)$, $a,b\in\{\pm1\}$, giving eigenvalues greater than 750. The third derivative tensor at the center has Frobenius norm below 13,500. The absolute sum $\sum|c_k|\|k\|_2^4$ is below 4,700,000. Along every displacement of length $r\le7/200$, Taylor's formula therefore gives
$$
 F\ge r^2(375-13500r/6-4700000r^2/24)>50r^2
$$
for $r>0$. Conjugation gives identical control at the opposite orientation.

For the rest of the angular torus use multilinear interpolation with spacing $s=2\pi/N$. The one-dimensional linear interpolation error is at most $s^2\|F''\|_\infty/8$ by the two-point remainder formula. Successive interpolation operators are contractions, so the errors add. The checker bounds $\sum|c_k|\|k\|_2^2<232000$. A cell is certified if every corner value computed below exceeds $1/50+232000(44/(7N))^2/8$. Every other cell touches an unresolved node. At $N=32$ all unresolved nodes lie within six grid steps in maximum norm of one of the two centers. Enlarge by one step and double the resolution. Conjugation permits refining only the positive box. Repeat with the enclosing box of the unresolved nodes and a one-step margin. At $N=4096$ the remaining maximum radius is six steps. The Euclidean radius is at most twice this, below $7/200$. Thus the center argument closes the entire domain.

The grid values use signed 64-bit integer arrays. To enclose each sine and cosine, start at the endpoints of the first quadrant and bisect by the positive half-angle identity with outward integer square roots in units of $2^{-128}$. Reflect to the other quadrants. The final integer components in units $B^{-2}$, $B=2^{20}$, each differ by at most one such unit. Contract one index at a time. Each complex multiplication table is split into high and low digits at base $B$. The checker first bounds each source row's absolute sum times $B$ by $2^{62}$, with a separate overflow check before forming the sum. The low product is rounded after division by $B$, then combined with the high product and divided by $B$ with floor rounding. The complex rounding error per output is below two integer units. Starting at $e_0=0$, a bound in physical polynomial units after one more axis is
$$
 e_{j+1}=25(1+2/B^2)e_j+2\cdot71000/B^2+2/3276800 .
$$
Indeed the true partial transform has coefficient absolute sum at most the original sum, below 71,000, for each remaining row. The checker verifies $e_4<1/50$. This proves $F\ge0$ for arbitrary real angles. The sampled nodes alone would not suffice.

## 3. Transfer to arbitrary periods

Average the bound just proved over all translated two-by-two patches, repeated as plane motifs. This averaging preserves $G$ and $h$ exactly. Each nearest-neighbor pair of a patch becomes a repeated forward or reversed pair in the motif, with the same cosine of the sum. It remains to compare the two values of $\mathcal P$.

We give the estimate for one closed walk of length $n=2i+4j$. List the faces in its winding with multiplicities and orientation, using $m$ unit factors $z$ or $\bar z$. Splitting at self-intersections into simple cycles gives $m\le k=\lfloor n^2/16\rfloor$. The face positions $p_l$ can be translated into a centered rectangle with $|p_l|_1\le n/4$, since the sum of the horizontal and vertical spans is at most $n/2$. For each $p_l$ let $r_l$ be its parity representative in $\{0,1\}^2$. Both $p_l-r_l$ and $p_l+r_l$ are even-coordinate vectors requiring at most $b=\lfloor n/8\rfloor+1$ two-step moves. Denote translations by $S^p$. A product with all $p_l$ replaced by $r_l$, averaged over the basepoint, represents a particular alignment of the repeated patch. Include all four choices of representatives, using independently $\{0,1\}$ or $\{0,-1\}$ on each axis. These give precisely the four motif origins under translation averaging.

Pair the walk and its rotation by $\pi$ with the corresponding opposite choices of representatives. For one orientation write $X_l$ for $z$ or $\bar z$ at the basepoint and $L_l=\prod_{j\ne l} S^{r_j}X_j$. Expanding the product to first order around the representatives yields the sum of
$$
 L_l(S^{p_l}-S^{r_l})X_l
$$
and a remainder of mean absolute value at most $\binom m2 b^2D_2$. This follows by telescoping once, then replacing each remaining changed factor by its reference in a second telescoping sum. All unchanged factors have modulus one. Each displacement costs at most $b\sqrt{D_2}$ in root mean square. The rotated walk has the same bound.

In the rotated first-order sum replace its coefficient by $L_l$. The root mean square cost per coefficient is at most $2(m-1)\sqrt{D_2}$ since $2r_j$ needs at most two moves. With the averaging factor $1/2$ this contributes at most $m(m-1)bD_2$. The paired differences now factor exactly,
$$
 S^p+S^{-p}-S^r-S^{-r}=(1-S^{-p-r})(S^p-S^r).
$$
Move the first factor onto $L_l$ by translation invariance. Its root mean square is at most $(m-1)b\sqrt{D_2}$. The remaining paired linear contribution is at most $m(m-1)b^2D_2/2$. In total the cost per walk is bounded by $k(k-1)(b^2+b)D_2$. This step removes the first-order dependence on the two-step variation.

Multiply by $|a_{ij}|$ and the number of returns for each pair of exponents. After the $j$ coarse steps let $(x,y)$ be their net displacement in coarse units. The two diagonal coordinates of the ordinary walk have independent signs. Thus its number of completions is $\binom{2i}{i-2(x+y)}\binom{2i}{i-2(x-y)}$, using zero outside range. Summation over coarse steps and monomials in the [checker](../tools/verify_flux_motif.py) gives the exact total cost coefficient $13143828770643/160<83\cdot10^9$. This proves (1).

## 4. What has not been certified

The coefficients of $P$ were selected by a sampled linear program, then verified independently on both spectral branches and the entire four-angle torus. A separate [search](../tools/search_short_polynomial.py) allowed all plaquette angles to vary independently in seven other cell shapes. Across 42 starts the smallest observed ratio $(16150h-\mathcal P)/d$ was about 932 in millionths of hopping. [Search record](../verification/short-search.txt) These searches test the sufficient polynomial inequality. Its failure would require a new energy comparison before making any claim about B. The [global theorem](global-sos.md) handles arbitrarily long periods with a different comparison.
