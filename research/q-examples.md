# All-holonomy certificates at three additional finite sizes

The comparison below uses $N=L^2/q$ fermions. For $q=8,9,12$ we compare an explicit zero-plaquette-flux trial field with the entire family of uniform $2\pi/q$ fields. The bounds are per particle in units of the hopping modulus. The separate [one-ninth theorem](ninth-flux.md) proves a large-square result for fixed $q=9$ using a different competitor.

| $q$ | $L$ | $N$ | Uniform energy minus trial energy, divided by $N$ |
|---:|---:|---:|---:|
| 8 | 4 | 2 | $>121/1000$ |
| 9 | 6 | 4 | $>1/10$ |
| 12 | 6 | 3 | $>1/100$ |

## A uniform spectral bound

Use $H=-(U+U^*+V+V^*)$ with the two magnetic shifts obeying $UV=e^{2\pi i/q}VU$, up to orientation. Changing the overall sign is a bijection of phase configurations and preserves plaquette flux. The commuting central operators $U^q,V^q$ split the space into joint eigenspaces. Choose an eigenvector of $V$ in each such space and follow its orbit under $U$. The first $q$ vectors have distinct $V$ eigenvalues, close after $q$ steps up to a phase, and span an invariant block. Iterate on the orthogonal complement. Every block of $-H$ is consequently a $q$-cycle with a hopping twist and a diagonal $2\cos(v+2\pi k/q)$.

Let $T$ be the forward cyclic shift and $C=\operatorname{diag}(e^{2\pi ik/q})$. In a gauge spreading the horizontal twist uniformly, each block is $e^{iu}T+e^{-iu}T^*+e^{iv}C+e^{-iv}C^*$. Taking absolute values of the components of a trial vector shows that setting the twist of $T$ to zero cannot decrease the largest eigenvalue. The discrete Fourier transform exchanges $T$ with $C$ up to inversion, so the same argument then removes the twist arising from $v$. Thus the top of the spectrum of every such block is bounded by the largest eigenvalue $\rho_q$ of the untwisted cycle with diagonal $2\cos(2\pi k/q)$. The occupied mean energy of $H$ is at least $-\rho_q$. This argument allows arbitrary holonomies even if a particular finite torus lacks some central characters.

## Explicit plane waves and exact arithmetic

Under a flat field any $N$ distinct grid momenta give an admissible Slater state. Select the two lowest adjacent plane waves in one axis for $N=2$, three corners of the smallest momentum square for $N=3$, and all four corners for $N=4$. Translate the chosen indices by their negative centroid using the two boundary twists. The dispersion for $H$ is $-2(\cos k_x+\cos k_y)$. The negative of the trial energy per particle is therefore, respectively,

$$
2+2\cos(\pi/L),\qquad
\frac43[2\cos(2\pi/(3L))+\cos(4\pi/(3L))],\qquad
4\cos(\pi/L).
$$

To certify the band edge, choose a strictly positive trial vector $p_j$. If $(Mp)_j<r p_j$ at every vertex for the real Harper matrix $M$, then $\rho_q<r$. Indeed after adding $2I$ the matrix is nonnegative, and diagonal conjugation by $p$ bounds its spectral radius by its largest row sum. The [verification program](../tools/verify_q_examples.py) lists the vectors, rational upper diagonal bounds and all row comparisons. It also certifies the trigonometric inequalities by Machin's formula and rational Taylor remainders. The resulting pairs (upper bound on $\rho_q$, lower bound on negative trial mean) are $(3293,3414)/1000$, $(3364,3464)/1000$ and $(3517,3527)/1000$. [Exact output](../verification/q-examples.txt)
