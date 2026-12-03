# Unrestricted variational constraints and exclusion of real plaquette fields

Take the unit-hopping square torus with even side $L$, $V=L^2$ and $N=V/4$. Let $e(A)=V^{-1}\sum_{j\le N}\lambda_j(H_A)$ and $s(A)=-e(A)$. Write $e_U$ for the best uniform-quarter-flux energy per site with both twists free. A competitive field means $e(A)\le e_U$. The estimates below allow different phases on every edge. They exclude several classes of competitors while leaving the unrestricted global exponential bound undecided.

**Theorem 1 (no empty patches or unpinned bonds).** At $L\ge6$, take any unrestricted globally minimizing field, and any of its occupied rank-$N$ projections $P$. Every site satisfies $P_{xx}>8.5\times10^{-10}$, and every edge has $|P_{xy}|>10^{-10}$ and $H_{xy}P_{yx}=-|P_{xy}|$. These constants are independent of system size.

**Theorem 2 (extensive exclusions).** For $L\ge14$, if every plaquette phase equals $0$ or $\pi$ modulo $2\pi$, then
$$
 e(A)\ \ge\ -17825381496617/26214400000000
      > e_U+0.0023298.
$$
There are no assumptions about the spatial pattern or the Wilson loops. For arbitrary continuous phases, let $\epsilon_0$ be the spatial mean of the angular distance of each plaquette to its nearest element of $\{0,\pi\}$. Every competitive field has $\epsilon_0>0.0001769$ radians.

For $L>10$, round each flux to its nearest sign of $\pi/2$ (ties can be chosen either way). Let $\epsilon_{1/4}$ be the mean of the resulting unsigned angular errors and $f$ the fraction of unoriented neighboring plaquette pairs having opposite assigned signs. Every competitive field satisfies
$$
 f < 0.005398+186.958\,\epsilon_{1/4}. \tag{1}
$$
In particular, transition bonds constitute less than $0.54\%$ for a competitive field with exactly signed quarter flux on each plaquette. This moment estimate alone allows sparse domain walls. The later [four-step inequality](coarse-trace.md) excludes every nonconstant exactly signed pattern for even sides at least 118. The [continuous comparison](continuous-walls.md) also applies beyond the signed case.

**Theorem 3 (bulk-independent bound).** For $L>48$ and all bond fields,
$$
 0\le e_U-\min_A e(A)<0.0096461,\qquad e(A)>-0.691960161 .
$$
This is an energy-density estimate. It does not decay with $L$.

## Proof of the site and edge bounds

Joint minimization over phases and projections gives $H_{xy}P_{yx}=-|P_{xy}|$ individually on each bond. Consider simultaneous infinitesimal changes of the directed positive edge phases by $t a_e$ and let $J=H'(0)$. Let $Q=I-P$. Using an eigenbasis at $t=0$, define the antihermitian generator $S$ by $S_{ji}=-J_{ji}/8$ for $i$ occupied, $j$ unoccupied, and its negative adjoint for the other block. Use $e^{tS}Pe^{-tS}$ as trial projection at the new field. Expanding the joint trial energy, its quadratic coefficient is
$$
 \sum_e |P_{xy}|a_e^2-\frac{2}{8}\sum_{i\in P,j\in Q}|J_{ji}|^2
 +\frac{1}{64}\sum_{i\in P,j\in Q}(\lambda_j-\lambda_i)|J_{ji}|^2.
$$
The linear term vanishes. The diameter of the spectrum is at most eight by the row-sum norm bound. The quadratic coefficient must be nonnegative, hence
$$
 8\sum_e |P_{xy}|a_e^2\ \ge\ \|QJP\|_{\rm HS}^2. \tag{2}
$$
This proof uses no denominators depending on a spectral gap. For a single edge put $p_x=P_{xx}$ and $\ell=|P_{xy}|$. The corresponding current matrix is $J=i(H_{xy}|x\rangle\langle y|-\overline H_{xy}|y\rangle\langle x|)$. Computing $\mathrm{Tr}(PJ^2)-\mathrm{Tr}(PJPJ)$, with the real aligned product $H_{xy}P_{yx}$, gives
$$
8\ell \ge p_x+p_y-2p_xp_y+2\ell^2.
$$
Every occupied energy is strictly negative. Indeed any zero mode is determined by its values on two consecutive rows via the nearest-neighbor eigen-equation (the vertical inter-row hopping is diagonal and invertible). Thus the nullity is at most $2L$, and bipartite symmetry yields at least $(V-2L)/2\ge N$ strictly negative levels for $L\ge6$. By the same symmetry, the full strictly negative projector has diagonal $(1-(P_{\ker H})_{xx})/2\le1/2$. Accordingly
$$
  \ell\ge (p_x+p_y)/16,\qquad \ell\le\sqrt{p_xp_y},\qquad
  \min(p_x,p_y)\ge \rho\max(p_x,p_y),\quad \rho=(8-\sqrt{63})^2. \tag{3}
$$

To obtain a size-independent absolute bound let $S$ be the 13-site lattice ball of graph radius two about $x$, and let $\alpha=\sum_{y\in S}p_y$. Flatten only the internal phases of $S$ to obtain $H'$. The bipartite adjacency of the resulting open diamond has a Dirichlet eigenstate $\phi$, extended by zero, with $\langle\phi,H'\phi\rangle=-3$. On its four odd vertices the square of the adjacency has diagonal four, nearest angular entries two and opposite entries one, so its constant vector has eigenvalue nine. The induced ball agrees with the plane for $L\ge6$.

Remove one occupied unit eigenvector at $\lambda_N$, giving a rank-$(N-1)$ subprojection $P'$. The removed level satisfies $\lambda_N\ge-\sqrt8$ by bipartite symmetry, $\operatorname{Tr}H^2=4V$, and $N\lambda_N^2\le 2V$. The energy of $P'$ changes by at most $8\alpha$ under flattening, since $H'-H$ is supported on the patch with operator norm at most eight. If $\alpha<1$, orthogonalize $\phi$ against $P'$ and normalize the result to $\psi$. The trace-norm distance of the two pure-state projections is $2\|P'\phi\|\le2\sqrt\alpha$. Hence $\langle\psi,H'\psi\rangle\le-3+8\sqrt\alpha$. The trial projection $P'+|\psi\rangle\langle\psi|$ at $H'$ cannot beat the original unrestricted minimum. Consequently $8(\alpha+\sqrt\alpha)\ge3-\sqrt8$. The bound is automatic for $\alpha\ge1$. By (3),
$$
p_x\ge
\frac{\left[(\sqrt{1+(3-\sqrt8)/2}-1)/2\right]^2}
     {1+4/\rho+8/\rho^2}>8.53\times10^{-10}.
$$
Using (3) once more proves the edge claim. This argument forbids the free-edge mechanism associated with a zero optimizing correlation.

## Macroscopic coexistence precludes uniform bulk rigidity in a single sign

There are fields at distance of order one from both uniform orientations whose energy per site differs from $e_U$ by at most $4/L$. Split the torus into two vertical half-strips, and retain an optimal uniform field on one while conjugating its entries on the other. Choose any phases on the $2L$ edges joining the strips. After deleting these edges from both Hamiltonians, the block sums have identical spectra. Deleting one edge changes the occupied total energy by at most one: its Hermitian perturbation has positive and negative traces of size one, which bound the two variational differences. Thus $|E(A)-Ve_U|\le4L$. Away from the joins, macroscopically many plaquettes have each uniform sign. Their maximum angular deviation from the nearer *common* sign is at least $\pi$, and even its mean square stays bounded below. This invalidates global coercivity of energy density relative to a single orientation with an $L$-independent positive constant. It neither supplies a strict energy improvement nor rules out confinement for exact minimizers.

## Spectral moment inequalities for arbitrary fields

Let $x\in[0,4]$ denote a singular value of the bipartite hopping block, sampled uniformly from its $V/2$ singular values. Tag the upper half of this ordered list as occupied. Then $s(A)=\mathbb E[(x/2){\bf1}_{\rm occ}]$. Its even moments $M_j=\mathbb E[x^{2j}]=V^{-1}\mathrm{Tr}(H^{2j})$ are weighted counts of closed lattice walks. For $2j<L$ every wrapped walk of this length can be lifted to a closed planar walk. Define $C=\langle\cos\Phi_i\rangle$ and $D=\langle\cos(\Phi_i+\Phi_j)\rangle_{i\sim j}$ for adjacent plaquettes with the same orientation. Counting walks of lengths two, four and six gives
$$
 M_1=4,\qquad M_2=28+8C,\qquad M_3=232+144C+24D.
$$
For example the length-six walks consist of 232 zero-flux terms, 144 single-face terms and 24 two-adjacent-face terms per site after translation averaging and reversal. The trigonometric sum formula and Jensen's inequality give $D\ge2C^2-1$: for a pair the square of the mean of its two cosines is at most $\cos^2((\Phi_i+\Phi_j)/2)$. Lastly $M_{24}/16^{24}\le[\binom{48}{24}/4^{24}]^2$ for $L>48$ by comparison term by term with the zero-field walk count.

To certify Theorem 3 take $c_0=0.545445$, $w=0.00050113$, $z=0.079398$ and $\gamma=-0.00579083$. Set
$$
 P(x)=\gamma x^2+w\left[(144+96c_0)(x^4-28)/8-x^6\right]+z(x/4)^{48}.
$$
On the whole interval $0\le x\le4$, the exact polynomial certificates give $1.27718+P(x)\ge x/2$ and $0.34514+P(x)\ge0$. Averaging with the two tags, using the tangent $D\ge4c_0 C-2c_0^2-1$, gives $s(A)<0.691960161$. A second pair of degree-six envelopes yields, for $L>6$,
$$
 s(A)\le 0.67203528+0.03108423 C-0.01101860 D. \tag{4}
$$
Both bounds hold for arbitrary independent edge phases; (4) can be stronger when the two displayed moments are measured.

For the uniform comparison all twists can be averaged. Its bulk energy magnitude per site is the mean of $\sqrt{4+\sqrt{12+4T}}/4$, $T=(\cos u+\cos v)/2$ with $u,v$ independent uniform angles. A certified polynomial lower bound on the integrand for $-1\le T\le1$ is
$$
 [683007+26409T-2710T^2+500T^3-109T^4]/10^6 .
$$
Since $\mathbb E T^2=1/4$, $\mathbb E T^4=9/64$ and the odd moments vanish, this gives $-e_U\ge43668107/64000000=0.682314171875$. Here the best finite twist is at least as good as its mean. This proves Theorem 3. The recorded inequalities use rational decimal inputs, with interval positivity verified by Bernstein subdivision, including the interval squaring for this uniform comparison.

## Closing the real-flux sector and constraining chirality walls

Every closed planar walk $\omega$ contributes $\cos(\sum_p w_\omega(p)\Phi_p)$ to the orientation-averaged moment, where $w_\omega(p)$ is its signed winding around face $p$. At real plaquette holonomies $\chi_p=\pm1$, this reduces to $\prod_{p:\,w_\omega(p)\ {\rm odd}}\chi_p$. At signed quarter flux $\Phi_p=\chi_p\pi/2$, it vanishes for odd total winding; otherwise it equals $(-1)^{\sum w_\omega/2}$ times the same sign product. Averaging over translations, coordinate rotations and reflection is valid on the square torus. Rounding each flux to a prescribed sector with mean angular error $\epsilon$ changes $M_j$ by at most $\epsilon\sum_{\omega:|\omega|=2j}\sum_p |w_\omega(p)|$. This follows from the Lipschitz constant one of cosine. Rounded phases need not satisfy a global flux compatibility condition for this local walk estimate.

For real flux put $y=x/4$ and take the polynomial $\sum_{j=1}^6 a_j y^{2j}$ with coefficients
$$
(0.10081437,-3.47132865,34.46242141,-80.37425512,77.59748764,-27.26457349).
$$
Adding $0.94946$ majorizes $2y$ and adding $0.00001$ majorizes zero throughout $[0,1]$. In its averaged trace every nonempty collection of odd-winding faces through length 12 fits in a $4\times4$ plaquette window, except a straight row of five faces. This is checked by exhaustive enumeration of the walks (the latter shape has combined multiplicity 48). Bound the absolute contribution of the row by its coefficient magnitude. For each remaining shape average its sign product over its dihedral images and every placement inside the window. Averaging this local quantity over window origins returns exactly the desired torus expectation, irrespective of phase correlations. The maximum over the $2^{16}$ window sign patterns is bounded by enumerating all of them using an integer Walsh transform. This gives the all-field bound
$$
s(A)\le 17825381496617/26214400000000+
  (1380713753567261/104857600000000)\epsilon_0. \tag{5}
$$
The strict exclusions follow from the uniform reference. Earlier numerical work specifically studied fluxes restricted to $0,\pi$ at fillings including one quarter. Inequality (5) bounds that whole sector against the continuous matched field on the same torus. [Prosko, Lee and Maciejko, Sec. IV](https://arxiv.org/pdf/1708.08507#page=9)

For signed quarter flux use instead the degree-ten polynomial with coefficients of $y^{2j}$ given by
$$
 (0.0278425685,-1.38347478,18.5803042,-34.7482948,19.8885817)
$$
and occupied and empty constants $0.974086,0.000002$. To bound a sign product, pair the faces of its even mask by minimum total Manhattan distance $d$. A negative product requires a sign change along at least one of the chosen connecting paths. Averaging the union bound over translations and dihedral images gives probability at most $d f$. For the two-neighbor mask that probability is exactly $f$. Collecting all coefficients up to length ten before applying this estimate gives
$$
 s(A)\le\frac{11181005682841}{16384000000000}
 -\frac{7300727149}{327680000000}f
 +\frac{1706160856289}{409600000000}\epsilon_{1/4}. \tag{6}
$$
Comparison with the exact uniform lower bound gives (1).

All displayed envelope certificates can be replayed with the Python standard library. The program enumerates orientations and windings rather than using tabulated multiplicities for (5)–(6). The Bernstein and Walsh arithmetic uses only integers and rational numbers; the reported floating-point values are summaries. The phase and projector arguments in Theorem 1 are analytic. [Verification program](../tools/verify_global_moments.py) · [Exact output](../verification/global-moments.txt)

