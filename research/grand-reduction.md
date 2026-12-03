# Testing the unrestricted problem at one chemical potential

Let $\mu_0$ be the [stationary chemical potential](uniform-mixtures.md), $\omega_U=U_\infty-\mu_0/4$, and $\omega(A)$ the plane grand potential per site of a periodic field at $\mu_0$. For a torus field take its periodic lift. Write $d(A)=G+h$ with the [one-face and adjacent-pair observables](coarse-trace.md). These are averages. They vanish together precisely on either constant quarter flux.

## 1. An unrestricted counterexample test with the density left free

The following statements are equivalent.

1. Every periodic field at filling $1/4$ has bulk energy per site at least $U_\infty$.
2. Every periodic field, with the particle number allowed to vary, satisfies $\omega(A)\ge\omega_U$.

The second statement implies the first by the variational principle. For the converse suppose some periodic pattern has $\omega(A)=\omega_U-\Delta$ with $\Delta>0$. Take its grand-minimizing occupation at density $\rho$ and energy $e=\omega_U-\Delta+\mu_0\rho$. Use a fraction $\beta$ of this phase. For the rest use constant flux $2\pi x$ at filling
$$
 x=\frac{1/4-\beta\rho}{1-\beta}.
$$
For sufficiently small $\beta>0$, $x$ belongs to the interval of the [exact gap count](finite-radius.md). There the natural filled-band density is $x$ and
$$
 e_x(2\pi x)=U_\infty+\mu_0(x-1/4)+O((x-1/4)^2).
$$
Indeed the grand derivative vanishes at the reference and the [spectral series](uniform-mixtures.md) gives bounded second derivative nearby. Thus the mixture has mean density $1/4$ and energy $U_\infty-\beta\Delta+O(\beta^2)$, strictly lower for some fixed $\beta$.

For a direct finite construction compress the two infinite one-body density matrices to disjoint large rectangles of these area fractions. Each is a positive contraction. Choose dimensions of the first rectangle to contain complete periods. Surface bonds cost at most a constant per bond, and area rounding and any trace discrepancy are $o(V)$. Adjust the eigenvalues of the direct-sum contraction within $[0,1]$ to restore trace $V/4$, at energy cost at most four times the trace correction. The canonical energy is no larger than the trial trace by the variational principle. The same construction works for arbitrarily large target squares and can be repeated periodically at boundary cost $o(V)$. This contradicts statement 1 and would violate the proposed exponential inequality by an extensive amount. The construction requires only one strict grand-potential witness, at **any** filling.

## 2. A twist estimate proportional to the density of nonuniformity

A constant total twist error would conceal a small number of defects. For every even $L\ge12$ and every field, one has the more local estimate
$$
 E(A)-E_U\ \ge\
 V[\omega(A)-\omega_U]-450\tau R^2-O_j(L^{-j})
 \ \ge\
 V[\omega(A)-\omega_U]-160000d(A)-O_j(L^{-j})
 \tag{1}
$$
for any fixed positive integer $j$, uniformly in the field. Here $R=(H^2-4I)^2-12I-T$ and $\tau$ is normalized trace. The error multiplying $d$ is in **total** energy. A finite number of changed bonds therefore costs only $O(L^{-2})$ in this comparison.

Write $f(x)=\min(x-\mu_0,0)$ and let $F$ be its convolution with the uniform probability on $[-0.005,0.005]$ followed by an even smooth probability density on the same interval. Then $F$ is smooth and $r=f-F$ is supported within $0.01$ of $\mu_0$. It is 1-Lipschitz with $r''\le100$ in the sense of distributions. Twist the two axes by $\theta\in[-\pi,\pi]^2$, distributing the angles evenly over their $L$ steps, and write $H_s$ for twists $s\theta$. Averaging $\mathrm{Tr}\,f(H_1)$ over $\theta$ gives $V\omega(A)$ by Bloch decomposition. The trace of $F(H_s)$ differs from its twist average by $O_j(L^{-j})$, since polynomial walks shorter than $L$ do not wind and the Chebyshev coefficients of $F$ decay faster than every power.

Smooth $r$ once more by an arbitrarily narrow nonnegative mollifier so that its support lies within $0.02$ of $\mu_0$. The two derivative bounds persist. Denote by $M_s$ the number of eigenvalues in this interval. In an eigenbasis of $H_s$, differentiation of the spectral trace gives
$$
 \frac{d^2}{ds^2}\mathrm{Tr}\,r(H_s)
  =\mathrm{Tr}\,r'(H_s)H_s''
   +\sum_{i,j}\frac{r'(\lambda_i)-r'(\lambda_j)}{\lambda_i-\lambda_j}
       |(H_s')_{ij}|^2
  \le M_s(\|H_s''\|+200\|H_s'\|^2).
$$
The divided difference uses the derivative on a repeated eigenvalue. The identity follows first for powers by the product rule, then for smooth functions by uniform polynomial approximation of the second derivative and two integrations. The sum vanishes when both levels are outside the support interval. The row bounds are $4\pi^2/L^2$ and $4\pi/L$ for the second and first derivatives, respectively.

For any normalized eigenvector in the support, $(\lambda_i^2-4)^2<2$ while $12+T_s\ge8I$. Hence $\|R_s v_i\|\ge6$ and $36M_s\le\mathrm{Tr}\,R_s^2=\mathrm{Tr}\,R^2$. The last equality uses the absence of winding at length eight. Integrate the second derivative twice and average over symmetric $\theta$, canceling the linear term. The mollification limit is uniform in the function values at each fixed size. The first bound in (1) follows since $3204\pi^2/72<450$. The second follows immediately from the [eight-step identity](continuous-walls.md) and $450\cdot352<160000$.

A separate, coarser check uses only local gauges. At a site $z$ compare locally with uniform sign $\sigma$ nearest to the phase of the face indexed by $z$. The chord distance there is at most $\sqrt2|\cos\Phi_z|$. Passing along an adjacent pair costs at most $|1+e^{i(\Phi_p+\Phi_q)}|$ in this comparison, because $w\mapsto-\bar w$ is an isometry fixing both $i$ and $-i$. A face in the radius-four square can be reached within eight steps. Averaging over $z$, each fixed step has root mean square error at most $2\sqrt h$. The root mean square chord distance of each face from the chosen local sign is at most $\sqrt{2G}+16\sqrt h$. In relative axial gauge, telescope the unit factors in every walk. The same 232 absolute winding count as in the finite-radius proof controls the row difference. The four straight transports based at the site have zero relative phase. Since $R$ vanishes in the uniform field,
$$
 \tau R^2\le232^2(\sqrt{2G}+16\sqrt h)^2\le232^2\cdot258\,d(A).
$$
This also gives a bound proportional to the same defect density, with a larger coefficient.

## 3. A sufficient bulk estimate for the sharp finite result

If there were a constant $c>0$ for which
$$
 \omega(A)-\omega_U\ge c\,d(A)
 \tag{2}
$$
for every periodic bond field, then every competitive target field would have $Vd(A)\to0$ by (1). The largest absolute cosine would tend to zero and all closest signs would agree. The finite-radius theorem would give the full reverse inequality and localization of every minimizer.

More precisely, any sequence of distant competitive fields has $Vd(A)$ bounded away from zero. Either some cosine stays bounded away from zero, or two adjacent nearly signed quarter fluxes have opposite signs. If statement 1 holds, such a sequence must have
$$
 0\le\frac{\omega(A)-\omega_U}{d(A)}\le\frac{160000+o(1)}{V}.
$$
The argument does not infer (2) from statement 1. The [global Gram inequality](global-sos.md) rules out both exceptionally small excess relative to nonuniformity and negative grand excess.

## 4. Numerical search for a bulk witness

The [search program](../tools/search_grand_cells.py) optimizes every independent bond phase at an approximation $\mu=-1.7558798909781655$. Occupation is recalculated at each step. Twelve rectangular cells of area 9 through 49 include periods incompatible with exact uniform quarter flux. Each cell uses four perturbed quantized-flux starts, two checkerboard modulations and six random starts. A directional finite difference checks the grand gradient. Uniform reference energy is computed independently on a $4\times4$ cell. Validation uses $11\times11$ and $17\times17$ twist grids with independent offsets.

Of 144 endpoints, 99 had sampled final filling different from $1/4$. The smallest fine-grid excess in that group was about $7.44\times10^{-5}$ per site. The best apparent training advantage of $8.97\times10^{-7}$ became smaller than $10^{-14}$ in magnitude on both validation meshes. No negative excess was resolved. This search supplies neither an exact optimum nor a lower bound. [Recorded energies, fillings and local observables](../verification/grand-cells.txt)

A [second experiment](../tools/search_grand_ratio.py) optimized $\omega-bd$ on seven cells with twelve starts each. It initialized $b=0.009$ and updated $b$ at most five times from the ratio on a separate $11\times11$ grid. Only ratios with $d\ge10^{-5}$ were retained. Each start contributed the candidate with the smallest such ratio to a $19\times19$ validation. The smallest final sample was about $0.00448165$. This is a search over particular cells and initial conditions. The [finite polynomial tests](finite-test.md) address the infimum over all periods analytically, with large error constants. [Recorded ratios](../verification/grand-ratio.txt)
