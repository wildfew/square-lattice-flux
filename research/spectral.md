# Spectral energies with a kink

The existence proof uses the local Chebyshev moments of the spectral measure. The explicit certificates for one-third and quarter filling use separately constructed interpolants. [One-third certificate](third.md) / [Quarter-flux certificate](quarter-ratio.md)

## 1. Hypotheses and conclusion

Use the notation of [Theorem 1](local.md), including the reference polynomial $P$ and the local defect $D$. Let $\nu_z$ be a probability measure on $[-L,L]$ associated to each periodic configuration $z$. Write $T_n(\cos\theta)=\cos(n\theta)$ and $f(x)=\min(x-\mu,0)$. Assume the following.

1. Each Chebyshev moment $\int T_n(x/L)\,d\nu_z=\langle p_n\rangle$ has a real reflection-invariant Laurent representative supported in a cube of radius at most $C(n+1)^u$, with the absolute value of the function and each partial angular derivative through order two bounded by $C(n+1)^u$ for some common $C,u$. All constant wells give the same moments.
2. For an interval $I$ containing $\mu$ in its interior, $\nu_z(I)\le A\langle D\rangle$ for all inputs. This assumption includes the reference gap. It permits spectra passing through $\mu$ away from the wells.
3. The real local reflection-invariant defect $d$ has pointwise value zero at the constant wells and $c\langle D\rangle\le\langle d\rangle\le C'\langle D\rangle$ with $c>0$. Let $\Delta(z)=\int f\,d(\nu_z-\nu_U)$ for any constant well $U$, and suppose $\gamma=\inf_{\langle d\rangle>0}\Delta/\langle d\rangle>-\infty$.

**Theorem 2 (spectral reduction).** For every $\epsilon>0$ there is a finite local real reflection-invariant polynomial $F_\epsilon$, zero at all constant wells, with
$$
 \left|\Delta-\langle F_\epsilon\rangle\right|\le\epsilon\langle d\rangle . \tag{1}
$$
For every $b<\gamma$ some such polynomial and finitely many local polynomials $v_j$ satisfy
$$
 \langle F_\epsilon-(b+\epsilon)d\rangle=\sum_j\langle |v_j|^2\rangle. \tag{2}
$$
Together (1) and (2) certify the lower bound $\Delta\ge b\langle d\rangle$. If $P,p_n,d$ have coefficients in $\mathbb Q(i)$, rational $b$ admits rational $\epsilon$, a rational complex $F_\epsilon$ and a rational complex Gram matrix in (2). For the claim about rational data the coefficients used to approximate the smooth function may be chosen rational. An effective search also requires computable input constants, interval data and local representatives.

The condition on $\gamma$ can equivalently be replaced by stationarity of the smoothed constant-field response at every well, for a smoothing supported inside $I$ as in the proof. The estimates below show both implications.

## 2. Proof

Convolve $f$ with a smooth, nonnegative, even probability kernel of support $[-\eta,\eta]$, where $[\mu-\eta,\mu+\eta]\subset I$. Denote the result by $F$. Concavity and unit Lipschitz norm give $0\le f-F\le\eta$ supported in that interval. Thus the relative loss is at most $\eta A\langle D\rangle$. This controls it even if a competitor has spectral weight exactly at the kink.

Write $F(L\cos\theta)=\sum_{n\ge0}a_n\cos n\theta$. By integration by parts the coefficients decay faster than any power for fixed $\eta$. The uniform-field series is differentiable term by term. Along a constant field near each reference angle the defect is $O(\theta^2)$ in the angular displacement. The smoothed difference is bounded below by $-C_\eta\theta^2$ by the finite lower ratio and the smoothing loss, and is zero at that angle. Its derivative therefore vanishes.

For a derivative value list $a=(a_s)_{s\in S}$ let $\mathcal L(a)$ be the real part of $P r$ with $\deg r<|S|$ and $isP'(s)r(s)=a_s$. This is the linear operator of the [local proof](../PAPER.md#proof-of-theorem-1). For coordinate $j$ let $a_{nj}$ be the list of its derivatives of $p_n$ at the constant wells. Set
$$
 Q_n=p_n-p_n(U)-\sum_j\mathcal L(a_{nj})(z_j).
$$
Every $Q_n$ vanishes through first order at every well. In the spatial mean the correction is the mean of $\mathcal L(\sum_j a_{nj})(z_0)$. Consequently the corrections summed with weights $a_n$ vanish exactly by the stationarity just proved. Thus
$$
 \int F\,d(\nu_z-\nu_U)=\sum_n a_n\langle Q_n\rangle . \tag{3}
$$
Reflection invariance is preserved by the correction. Under the rational hypotheses $p_n(U)$ is rational because the restriction to the common diagonal reduces to a constant modulo $P$. The derivative construction is over the same field.

We detail the domination needed for truncating (3). Choose a closest well $s$ to the central site. There is a fixed $K$ with $|z_0-s|\le K|P(z_0)|$, by simplicity of all roots and compactness. To compare a site $j$ within radius $R_n$ to the same $s$, follow at most $d_{\rm lat}R_n$ edges, where $d_{\rm lat}$ denotes the spatial dimension. Every step has root mean square at most $\sqrt{\langle D\rangle}$ by translation. The principal angular differences $u_j$ from $s$ therefore satisfy
$$
 \langle |u_j|^2\rangle\le (\pi/2)^2(K+d_{\rm lat}R_n)^2\langle D\rangle .
$$
Taylor's formula along the straight segment in these angular coordinates gives $|Q_n|\le B_n(\sum_j|u_j|)^2/2$ if $B_n$ bounds all second partials. The operator $\mathcal L$ has finite norm from the fixed value list space to the twice differentiable functions, so $B_n$ grows at most polynomially. If $m_n$ is the number of sites in the cube, Cauchy–Schwarz gives
$$
 \langle |Q_n|\rangle\le W_n\langle D\rangle,\qquad
 W_n=\tfrac12 B_n m_n^2(\pi/2)^2(K+d_{\rm lat}R_n)^2 .
$$
In particular stationarity alone implies a finite absolute relative bound. Replacing $a_n$ through degree $N$ by rational $b_n$ and discarding subsequent terms costs at most
$$
 \left(\eta A+\sum_{n\le N}|a_n-b_n|W_n+\sum_{n>N}|a_n|W_n\right)\langle D\rangle
$$
including smoothing. Choose $\eta$ small, then $N$ large, then accurate coefficient approximations, to obtain (1). A finitely differentiable piecewise polynomial kernel with enough derivatives also works, by taking the integration-by-parts order at least three above the growth degree of $W_n$.

Choose $\epsilon$ with $2\epsilon<\gamma-b$. The left side of (2) has strictly positive infimum relative to $\langle D\rangle$. Apply Theorem 1 with target zero. This proves Theorem 2. $\square$

### An effective consequence

Suppose the preceding bounds are effective, the spectral data can be evaluated with certified error on individual periodic patterns, and these evaluations and $d$ are continuous at each fixed period. Under the rational hypotheses $\gamma$ is computable to arbitrary absolute accuracy. Enumerate approximation bounds and rational Gram matrices on increasing finite supports to get lower bounds. Equality of spatial averages of Laurent polynomials on **all** periods is exactly coefficient equality after collecting translations. Sufficiency follows by averaging. For necessity take a period exceeding twice the maximum coordinate span of the union of the finite supports, so distinct translated exponent patterns cannot coincide by wraparound except by an actual translation. Fourier uniqueness on that finite product of circles gives the assertion. Positive semidefiniteness is a finite rational test. In parallel, enumerate periodic rational circle points of positive defect, using interval enclosures for upper bounds. These points are dense at each period by rational parametrization. The two enumerations approach the same number by Theorem 2 and continuity. Stop once the desired gap between bounds is reached. This is an existence algorithm and can be very expensive. At a proposed threshold equal to the infimum the strict search need not halt.

## 3. How the two flux problems meet the hypotheses

The measure $\nu_z$ is the plane density of states, $L=4$. For $p_n$ average the diagonal of $T_n(H/4)$ over the four corners of a central face. Closed walks use only faces within radius $n+1$. Reflection reverses the oriented flux, while conjugation restores it without changing a real diagonal. The norm of $T_n(H/4)$ is at most one. Freezing all variables except two leaves frequencies bounded by $(n+1)^2$ in each by the path length bound on winding. Each Fourier coefficient has modulus at most one, so partial derivatives up to order two grow at most as a constant times $(n+1)^8$. Every coefficient is rational complex. Conjugate wells have the same moments.

The spectral mass hypothesis follows from the residual bound (2) of the [transfer appendix](transfer.md), by the eigenvector argument there. For incommensurate mean flux use continuous cutoffs supported inside a slightly larger interval, then pass by continuity. Comparability and rationality of the two defects are established [here](local.md). The stationary slopes are obtained by cancelling the linear term in each trace expansion, in [equation (8) for one third](third.md) and [§2 for one quarter](global-sos.md). Alternatively the explicit lower bounds imply the required finite lower ratio directly. For illustration the [one-quarter error calculation](finite-test.md) supplies more concrete constants and a one-sided estimate on the optimal ratio.

At half filling, the $\pi$ reference bands $\pm2\sqrt{\cos^2 k_x+\cos^2 k_y}$ put positive mass in every interval about the Fermi energy at zero defect. The uniform-flux cusp rules out (1) for the full energy. Reflection controls the high-frequency part from below and gives a sign to the low-frequency contribution. [Uniform cusp](dirac.md) / [Determinant argument](half.md)
