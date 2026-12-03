# A nonstationary uniform field at fixed filling one ninth

Consider nearest-neighbor hopping of modulus one on the $L\times L$ square torus. The energy is the sum of the lowest $L^2/9$ eigenvalues. Uniform flux means oriented plaquette phase $2\pi/9$ and allows both noncontractible holonomies. This section uses a positive hopping operator $K$ and minimizes the energy of $H=-K$ by maximizing the occupied upper levels of $K$. Negating every bond preserves every plaquette phase and bijects the allowed fields.

**Theorem.** For every sufficiently large integer $m$ coprime to three, on the square of side $L=3m$ the uniform $2\pi/9$ field fails to minimize the energy at fixed density $1/9$. At an optimizing pair of uniform holonomies, a period-three modulation of arbitrarily small magnitude already lowers the energy. In addition, an interval certificate proves this conclusion for each $2\le m\le20$ coprime to three. In both assertions the number of particles is $m^2$.

## Reduction and uniform optimization

Write $\omega=2\pi/9$. Use horizontal unit bonds with seam $e^{i\alpha-i\omega Ly}$, and vertical phase $\omega x+\beta/L+\epsilon\sin(2\pi x/3)$. The extra flux of a plaquette in column $x$ is $\epsilon[\sin(2\pi(x+1)/3)-\sin(2\pi x/3)]$. The seam is periodic because $9\mid L^2$. At $\epsilon=0$ every uniform field is represented up to a site gauge, by matching its two holonomies to the reference field.

Vertical momenta unfold across the seam in cycles of three: adding $\omega L$ changes their index modulo $L$ by $L^2/9=m^2$, of order three. Representatives are $v=(2\pi l+\beta)/(3m)$ for $0\le l<m$. After unfolding, the horizontal cycle has length $3L=9m$ and twist $3\alpha$. Splitting it into nine-site Bloch blocks gives $u=(2\pi k+3\alpha)/m$, $0\le k<m$. The $m^2$ blocks are nine-cycles with seam $e^{iu}$ and diagonal $2\cos(v+\omega x+\epsilon\sin(2\pi x/3))$. The modulation repeats across each physical seam since $3\mid L$.

At zero modulation the cyclic determinant is

$$
D(z;u,v)=P(z)-2\cos u-2\cos(9v).
$$

Indeed the only terms involving the seam are the two oriented cycles. Shifting $v$ by $2\pi/9$ cyclically permutes the diagonal and preserves the determinant. Its Laurent degree in $e^{iv}$ is nine, and the product of all nine positive-frequency diagonal terms has coefficient $-1$ in $D$. This proves the stated formula, including its sign. Put $t=2\cos u+2\cos(9v)$ and let $R(t)$ be the largest root of $P(z)=t$.

For all real $u,v$, the top root exceeds $3.3$ and the second root lies below $3.3$. Here and below the rational checks are specified in the [arithmetic certificate](../tools/verify_ninth_flux.py). To see the uniformity, $P(3.3)<-4$ and $P$ is monic. Remove the vertex for which $|v+\omega x|$ modulo $2\pi$ is smallest. On the remaining eight-site path the diagonal is bounded coordinatewise by $2\cos((2r-1)\pi/9)$ with $r=1,2,3,4,4,3,2,1$. At $3.3$ every leading principal minor of the corresponding shifted majorant is positive. Sylvester's criterion and interlacing imply the second-root bound. Thus the highest level from each block is occupied for $H=-K$. The strict gap also permits differentiation in finite volume.

The zeros of $P'$ are real by Rolle's theorem applied to $P(z)=0$, the characteristic polynomial of a Hermitian block with $t=0$. Let $c$ be the largest such zero. On $z>c$, $1/P'(z)$ is a positive multiple of a product of reciprocal positive linear factors, and its derivatives strictly alternate in sign. The rule $\partial_t=P'(z)^{-1}\partial_z$ then shows $(-1)^{j-1}R^{(j)}(t)>0$ for every $j\ge1$, first on $t>P(c)$ and in particular on $[-4,4]$. This uses only the product rule: multiplying completely monotone functions and applying a negative derivative both preserve complete monotonicity.

For fixed $u$, summing over $l$ gives an $m$-point cosine grid for $2\cos(9v)$ because multiplication by three permutes the residues modulo $m$. Its grid angle is $3\beta$. The other grid has angle $3\alpha$. If $x_i=2\cos((2\pi i+\gamma)/m)$, these are the roots of the monic polynomial $2T_m(x/2)-s$ with $s=2\cos\gamma$. Differentiating the sum of $R(a+x_i)$ gives the order $m-1$ divided difference of $R'(a+x)$, of sign $(-1)^{m-1}$; continuity handles repeated endpoint roots. Hence a maximizer over *both* uniform holonomies is

$$
\alpha=\beta=\begin{cases}0,&m\ {\rm odd},\\ \pi/3,&m\ {\rm even}.\end{cases} \tag{1}
$$

## The first variation

Write $\theta=3v$. For fixed $u$, the derivative of the highest block eigenvalue with respect to $\epsilon$ at zero equals

$$
G_u(\theta)=\frac{A(R)\cos\theta+B(R)\cos(2\theta)}{P'(R)},
\qquad R=R(2\cos u+2\cos(3\theta)). \tag{2}
$$

To obtain the numerator without numerical differentiation, put $d_x=2\cos(v+\omega x)$ and let $M_x(z)$ be the eight-site path determinant obtained by deleting vertex $x$ from $zI-K$. Then the numerator at a free variable $z$ is

$$
N(z,v)=\sum_{x=0}^{8}-2\sin(v+\omega x)\sin(2\pi x/3)\,M_x(z).
$$

The deleted graph has no cycles, so $M_x$ is independent of $u$. Its cyclic translate is $M_0(z,v+\omega x)$. Summing the trigonometric polynomial of degree at most nine with weights $\sin(2\pi x/3)$ selects only frequencies congruent to $\pm3$ modulo nine. Reflection $v\mapsto-v$, $x\mapsto-x$ makes $N$ even. The only surviving terms are $A(z)\cos(3v)+B(z)\cos(6v)$. In particular $A=(N(z,0)-N(z,\pi/3))/2$ and $B=(N(z,0)+N(z,\pi/3))/2$.

The eight-term path recurrence $K_j=(z-d_j)K_{j-1}-K_{j-2}$ starting from $K_{-1}=0,\ K_0=1$ gives all the required constants. Outward-rounded rational arithmetic proves

$$
3.058<c<3.059,\quad -1950<P(c)<-1840,\quad
-3120<A(c)<-2940,\quad 190<B(c)<350. \tag{3}
$$

For the first enclosure the certificate checks opposite signs of $P'$ at the endpoints and positivity of every Taylor coefficient of $P''(3.058+x)$. Hence the critical point is simple and is the largest one. The other enclosures evaluate the displayed polynomials over this whole interval. These computations need no eigenvalue approximation.

## Controlled Fourier asymptotics

For $D=A$ or $B$ let $f_{D,n}(u)$ denote the coefficient of $w^n$, $w=e^{is}$, in

$$
F_D(w;u)=\frac{D(R(t))}{P'(R(t))},\qquad t=2\cos u+w+w^{-1}.
$$

Put $t_c=P(c)$ and $\eta=\operatorname{arcosh}((2\cos u-t_c)/2)>0$. Uniformly for $u\in[0,2\pi]$,

$$
f_{D,n}(u)=\frac{(-1)^n e^{-n\eta}}{\sqrt{\pi n}}\,
\left(\frac{D(c)}{\sqrt{2P''(c)(e^\eta-e^{-\eta})}}+O(n^{-1})\right). \tag{4}
$$

Here are details ensuring uniformity and the branch choice. The top inverse $R$ is holomorphic on $\mathbb C\setminus(-\infty,t_c]$. The critical values of the polynomial are real. Continue the top root from the positive real axis throughout the simply connected upper and lower half-planes and glue across $(t_c,\infty)$, where the real inverse has positive derivative. At its first branch point $R=c+\sqrt{2(t-t_c)/P''(c)}+O(t-t_c)$. For $|w|>1$ the imaginary part of $w+w^{-1}$ can vanish only on the real axis. The first exterior singularity is therefore the negative point $w_0=-e^\eta$, with an exterior radial cut extending outward. In its neighborhood,

$$
t-t_c=(e^\eta-e^{-\eta})(1-w/w_0)+O((1-w/w_0)^2).
$$

Substitution gives a convergent Puiseux expansion with leading power $-1/2$. For the positive Laurent coefficients, deforming their contour outward gives the same square-root coefficient estimate as for a Taylor series. Equivalently, subtract the negative Laurent powers, which are analytic at and outside the unit circle. The analytic terms of the local expansion extend through $w_0$, and the next nonanalytic term of exponent $1/2$ contributes $O(e^{-n\eta}n^{-3/2})$. After rescaling $w$ by $w_0$, the cut neighborhood, indented contour angles and contour norm bounds can be chosen uniformly: $u$ ranges over a compact interval, $e^\eta-e^{-\eta}$ is bounded away from zero, and the critical point is simple and isolated. This yields (4) and, in particular, a uniform $O(e^{-n\eta}/\sqrt n)$ coefficient bound. [Flajolet and Odlyzko, singularity analysis](https://algo.inria.fr/flajolet/Publications/FlOd90b.pdf)

Let $g_j(u)$ be the Fourier coefficients of (2) in $\theta$. They are real and symmetric. There is no coefficient of index divisible by three. For $m=3h+1$ and $m=3h+2$, respectively, multiplication by the two cosines in (2) yields exactly

$$
2g_{3h+1}=f_{A,h}+f_{B,h+1},\qquad
2g_{3h+2}=f_{B,h}+f_{A,h+1}. \tag{5}
$$

After removing the common factor in (4), the leading terms in (5) are $A(c)-e^{-\eta}B(c)$ and $B(c)-e^{-\eta}A(c)$. By (3) they have opposite, strict signs and each is bounded away from zero uniformly in $u$. In particular $g_m$ has one sign for all $u$ at each sufficiently large admissible $m$, and its magnitude is bounded below by a constant times $e^{-\eta h}/\sqrt h$.

At fixed $u$, the actual grid has $\theta_l=(2\pi l+\beta)/m$. Its mean current is exactly $2\sum_{j\ge1}g_{jm}(u)\cos(j\beta)$. By (4)–(5), the sum for $j\ge2$ is $O(e^{-\eta(2m-2)/3}/\sqrt m)$ uniformly; terms with index divisible by three vanish. For the optimal choices (1), $\cos\beta$ is either $1$ or $1/2$. The leading term thus fixes the sign for each $u$. The further average on the $u$ grid preserves it. This nonzero derivative of the occupied upper-level mean implies a strictly improving sufficiently small $\epsilon$ of the appropriate sign. The construction also works for the opposite flux orientation by complex conjugation. Its finite-size current decays exponentially and it yields no strict improvement of the infinite-volume energy density.

## Finite certificates and scope

The [integer interval program](../tools/verify_ninth_flux.py) separately verifies a nonzero derivative for thirteen sizes $6\le L\le60$, ending with $400$ particles. It bounds cosine and sine at rational multiples of $\pi$ by Taylor remainders and Machin's formula, isolates each occupied root by determinant sign and the global band separator, and evaluates (2) using the nine path minors. At $L=60$ the occupied upper-level mean derivative lies between $66744\cdot10^{-27}$ and $66745\cdot10^{-27}$ per particle. All displayed endpoints are rational. The [record](../verification/ninth-flux.txt) includes every size. The analytic family follows from (1)–(5), independently of extrapolation from these sizes.

An independent [Lean computation](../lean/NinthFlux.lean) checks the opposite harmonic signs in (3) from width-two micro-unit enclosures of the 36 diagonal and perturbation inputs. The interval script certifies these input tables and the critical-point bracket. The Lean kernel reports only the standard propositional extensionality axiom. The analytic transfer argument is given above. [Lean command and axiom report](../verification/NinthFlux.txt)

The [square-factor criterion](square-denominators.md) proves related fixed-density results at 45 denominators. Lieb's named question specifies one quarter. The fixed one-ninth theorem concerns the density–flux rule for independent fermions with the same finite torus and phase-optimization conventions. Historical uniform-field energy calculations study the matching rule within the uniform family. [Lieb's original question](https://web.math.princeton.edu/~aizenman/OpenProblems_MathPhys/9802.OptFlux.html) · [Hasegawa, Hatsugai, Kohmoto, and Montambaux](https://doi.org/10.1103/PhysRevB.41.9174)
