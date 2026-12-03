# A certified transverse stiffness at every momentum

Consider the infinite square lattice at uniform positive quarter flux. Links have unit hopping modulus. Write $\mathcal H_\Phi(k)$ for the second variation of the occupied energy **per site** per squared, normalized plaquette-angle perturbation at wave vector $k$. Equivalently, take the sum of the second variations for the real and imaginary parts of the unit Fourier mode and divide by its squared plaquette amplitude. At $k_x\ne0$ a vertical link plane wave creates plaquette amplitude $|e^{ik_x}-1|$, so $\mathcal H_\Phi(k)=K_{yy}(k)/(2-2\cos k_x)$. Extend by continuity to the axes. The definition at zero for a homogeneous change of magnetic flux uses the bulk grand potential inside the first gap, as explained in the [fixed-neighborhood proof](fixed-neighborhood.md).

**Proposition.** $\mathcal H_\Phi(k)>1/200$ for every wave vector in the continuous two-dimensional Brillouin zone. The certificate includes *both* interpolation between momenta and the infinite spectral tail. The lower bound from its rational arithmetic exceeds $0.0066675$. A separate numerical susceptibility calculation gave a sampled minimum near $0.00748289$. [Integer verification](../tools/verify_bulk_stiffness.py) · [Output](../verification/bulk-stiffness.txt) · [Independent spectral diagnostic](../verification/quarter-bulk-screen.txt)

## Spectral series for the current

Let $W=H^4-8H^2+4I$. For the uniform quarter-flux magnetic shifts $U,V$ with $UV=iVU$ up to orientation, the Chambers identity is $W=U^4+U^{-4}+V^4+V^{-4}$. It follows also by applying the four-band characteristic polynomial in each Bloch block. Thus $\|W\|\le4$ and $D=(H^2-4I)^2=12I+W$. In the common first gap the occupied projector selects the negative, large-absolute-energy levels. Only its bipartite odd part enters the trace against an off-diagonal hopping variation. This part is exactly
$$
S(H)=-\tfrac14[H F(W)+(H^3-4H)G(W)],\quad
 F(x)=(4+\sqrt{12+x})^{-1/2},\quad G(x)=F(x)/\sqrt{12+x}.
$$
Indeed on the high band $(H^2-4I)/\sqrt D=+1$, on the inner band it is $-1$, and on the high band $H/\sqrt{4+\sqrt D}$ is the sign of $H$. This identity persists in an open gapped neighborhood for differentiating the current. For a vertical real link variation write $J=H'$ and $J'=H''$. The Hessian is the trace per site of $DS(H)[J]J+S(H)J'$. The formula applies in each periodic cell, then in its Bloch average. Each polynomial truncation is the derivative of a scalar polynomial primitive. Its Hessian respects site gauge invariance.

On $|x|=10$ both scalar functions have modulus at most $1/2$. Their Taylor coefficients $f_n,g_n$ are bounded by $10^{-n}/2$. At the uniform field and for vertical bond angles of modulus at most one, $\|J\|,\|J'\|\le2$ and $\|DW[J]\|\le640$. The norm bounds for the prefactor $f_nH+g_n(H^3-4H)$ and its derivative are $42\,10^{-n}$ and $53\,10^{-n}$. Differentiating the power $W^n$ costs at most $640n4^{n-1}$. Including the factor $1/4$ and combining sine and cosine probes gives a bound $(100+6720n)(2/5)^n$ for the $n$th term of $K_{yy}$. The response has degree at most $d_n=4n+4$ in either momentum coordinate, since its closed walks have length at most $d_n$. For each polynomial primitive, $K_{yy}(0,k_y)=0$: a vertical wave with zero horizontal momentum has zero flux, and a uniform twist leaves the bulk trace unchanged. Reflection in either axis and complex conjugation give separate evenness, so the first $k_x$ derivative is zero at $k_x=0$. Bernstein's inequality for trigonometric polynomials gives $\|\partial_{k_x}^2 K\|_\infty\le d_n^2\|K\|_\infty$. Taylor's bound and $4\sin^2(k_x/2)\ge4 k_x^2/\pi^2$ on $[-\pi,\pi]$ bound the quotient by $(5/4)d_n^2\|K\|_\infty$. The tail for $n\ge33$ is below $0.000757$: successive majorants have ratio below $1/2$. This also justifies the continuous extension of the summed quotient.

## Exact magnetic walks and division by the curl

Truncate the series after $n=32$. The square-root and division recurrences use the outward-rounded integer intervals of the [rational arithmetic module](../tools/verify_ninth_flux.py). The code chooses dyadic approximations to $f_n,g_n$ with error at most $2/2^{215}$ and expands the resulting odd polynomial $S_{\rm tr}(H)=\sum p_j H^j$. The coefficient replacement contributes less than $9\,10^{-36}$ to the final quotient, using the preceding majorants with $10^{-n}/2$ replaced by the actual coefficient error. The coefficients of the expanded polynomial and all following magnetic walk products are exact integers with a common denominator.

Let $A_n(x,y)=(H^n)_{(x,y),0}$ in the gauge with upward hopping $i^x$. A step increments $(x,y)$ by one of its four neighbors, weighted by $1,1,i^x,i^{-x}$. Reflection in either axis conjugates these walks. For a vertical edge at $0$ the derivative is $i|0\rangle\langle e_y|-i|e_y\rangle\langle0|$. At a vertical edge based at $(x,y)$ replace the phase $1$ by $i^x$. Directly differentiating $H^j$ inserts the first edge at each possible step. For $x>0$ the cross-edge Hessian entry is therefore
$$
 2\operatorname{Re}\sum_{a,b\ge0}p_{a+b+1} i^x
 \left[A_a(x,y)\overline{A_b(x,y)}
       -A_a(x,y+1)\overline{A_b(x,y-1)}\right].
$$
The same-edge diamagnetic contact is at $x=y=0$ and drops out of the next step. Call these coefficients $K_{x,y}$. To divide their Fourier symbol by $2-2\cos k_x$ use
$$
 Q_{j,y}=-\sum_{x>j}(x-j)K_{x,y}\quad(j\ge0),\qquad Q_{-j,y}=Q_{j,y}.
$$
The finite second differences recover $K$ for $x\ne0$. They also recover its coefficient at $x=0$, since both kernels sum to zero over $x$ for each $y$. Reflection gives $Q_{j,-y}=Q_{j,y}$. The implementation uses the positive quadrant and accumulates the indicated sums from their support boundary.

The resulting finite cosine series is evaluated at the $65\times65$ nodes of $[0,\pi]^2$, after rounding each reflected Fourier weight to a denominator $10^{13}$. The exact sum of all rounding errors is added back. Cosines at the rational angles are enclosed by Taylor series and evaluated on a denominator $10^{12}$ grid. The error in a product of two such cosines is at most $4\,10^{-12}$. For rounded cosine weights $a_{j,l}$, the error of bilinear interpolation is at most
$$
\frac{(\pi/64)^2}{8}\sum_{j,l}(j^2+l^2)|a_{j,l}|;
$$
apply the one-dimensional remainder successively in each coordinate. The certified node minimum is greater than $0.00748288$, the interpolation allowance is below $0.00005836$, and the spectral tail and all arithmetic allowances are included before testing the rational lower bound $1/200$. The reported decimal values only display the exact comparisons.

