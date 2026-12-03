# Finite local squares for relative energy bounds

## 1. A completeness theorem

Write $\mathbb T=\{z:|z|=1\}$. On $\mathbb Z^d$ let $\langle\cdot\rangle$ mean the average of translates on an arbitrary periodic configuration of circle variables. A local polynomial is a Laurent polynomial in finitely many of these variables. Its adjoint conjugates coefficients and reverses exponents. Real means self-adjoint in this sense.

Let $S\subset\mathbb T$ be nonempty and finite. Define
$$
 P(z)=\prod_{s\in S}(z-s),\qquad
 D=|P(z_0)|^2+\tfrac12\sum_{|e|_1=1}|z_e-z_0|^2 .
$$
Let $f$ be real and invariant under reflection of the sites in each coordinate hyperplane through the origin. Assume $f(s,\ldots,s)=0$ for all $s\in S$. Define
$$
 \gamma(f)=\inf_{\langle D\rangle>0}\frac{\langle f\rangle}{\langle D\rangle}
$$
over periods of unrestricted size.

**Theorem 1 (relative completeness).** If $\gamma(f)>-\infty$, every real $b<\gamma(f)$ admits a finite family of local Laurent polynomials such that on all periodic configurations
$$
 \langle f-bD\rangle=\sum_{\nu}\langle |p_\nu|^2\rangle . \tag{1}
$$
The supremum of the certified lower bounds equals $\gamma(f)$. If $f,P$ have coefficients in $\mathbb Q(i)$ and $b$ is rational, one can use a Hermitian positive semidefinite Gram matrix over $\mathbb Q(i)$. The individual elements of $S$ need not belong to this field.

The required support size and existence at $b=\gamma(f)$ are open questions. [Problem 7](../OPEN_PROBLEMS.md#p7)

The proof is in the [main text](../PAPER.md#proof-of-theorem-1).

## 2. Other defects and path representations

Suppose a real reflection-invariant local defect $d$ vanishes at the constant wells and
$$
 c\langle D\rangle\le\langle d\rangle\le C\langle D\rangle,\qquad 0<c\le C.
$$
If $\inf\langle f\rangle/\langle d\rangle>b$, apply Theorem 1 to $f-bd$ with target zero. Thus (1) holds with $d$ in place of $D$. It suffices that reflection invariance holds for a chosen representative of the spatial average. One can average representatives over reflections whenever the functional has this symmetry.

For $q=3$ take $P(z)=z^2+z+1$. The edge polynomial $|1+z+\bar w|^2/2$ and $|P(z)|^2+|P(w)|^2+|z-w|^2$ have the same two zeros on $\mathbb T^2$. Both have positive definite angular Hessians there. Indeed the two real columns of the derivative of $1+z+\bar w$ are $is,-i\bar s$, linearly independent over $\mathbb R$ at each primitive cube root $s$. Compactness gives comparability, which survives averaging. This example uses the rational **polynomial** clause of Theorem 1.

For $q=4$ take $P(z)=z^2+1$. On each edge put $(\cos^2\Phi+\cos^2\Psi)/2+1+\cos(\Phi+\Psi)$. Its zeros are the two constant pairs $\pm i$ and its first two terms already give a positive definite angular Hessian at each. The same argument applies. Local densities for either case are obtained by averaging over all neighbors of the origin.

On the square lattice a finite Laurent monomial of the face phases is the transport around finitely many oriented face loops joined to the origin by out-and-back paths. Their connectors cancel. A finite list may be padded by backtracking to a common even length. Thus the local Laurent squares can be expressed with paths at a common endpoint.

## 3. A sharp test on planar rotors

Write $z=x+iy$. Let $G=\langle x^2\rangle$ and let $B,C$ be the sums over the two positive axes of mean squared chords at distances one and two respectively. For $\lambda\ge0$ consider
$$
 E_\lambda=4G+B-\lambda C,\qquad D=4G+B .
$$
This is the defect in §1 with wells $\pm i$. The optimal relative bound across all periods is
$$
 \inf_{D>0} E_\lambda/D=1-2\lambda. \tag{2}
$$
For three consecutive sites labelled $0,1,2$ along each axis, expansion using $x^2+y^2=1$ and translation gives
$$
 2B-C+6G=\sum_{\rm axes}\left\langle
 (x_0-x_1+x_2)^2+
 \sum_{\sigma=\pm1}(1+\sigma y_0)(1-\sigma y_1)(1+\sigma y_2)
 \right\rangle\ge0 .
$$
Since $1\pm y=|1\mp iz|^2/2$, this is a finite sum of squares. We obtain $E_\lambda-(1-2\lambda)D=\lambda[2G+(6G+2B-C)]$. Stripes of alternating signs $\pm i$ with width $n\ge2$ give $G=0$, $B=4/n$, $C=8/n$ and saturate (2) at arbitrarily small defect densities.

For $\lambda<1/2$ only the two uniform wells minimize. At equality of the parameter with $1/2$ a periodic minimizer is exactly a sign field with no isolated single sign along either axis. Indeed $G$ must vanish and the products in the identity detect the two isolated triples. For $\lambda>1/2$ use $2E_\lambda=2G+(6G+2B-C)-(2\lambda-1)C$ and $C\le8$. The minimum is $4-8\lambda$, attained by signs reversing after two steps on each axis, for example the product of two $++--$ strings. These statements optimize across periods. A prescribed small torus may exclude a saturating pattern.

[Algebraic checks](../lean/LocalCertificate.lean) · [Rational diagnostics](../tools/check_xy.py) · [Run record](../verification/replay.txt)
