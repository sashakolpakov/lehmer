# Original-width binary subset sums at primorial orders

Let $r$ tend to infinity through the primorials and let $H_q(m,z)$ be the Rényi entropy in nats of the sum of independent fair bits on $1,z,\ldots,z^{m-1}$, for $0\le q\le\infty$. In particular $H_0$ is the logarithm of the number of distinct sums, $H_1$ is Shannon entropy and $H_2$ is minus the logarithm of the collision probability. Put $b=e^{-\gamma}/2$. For each $q$ there is a continuous function $h_q:[0,\infty)\to[0,b]$ with the following properties.

* For every prime $p\equiv1\bmod r$ with $\ln p\ge (b-o(1))r$ and every primitive order-$r$ multiplier $x$, one has $H_q(\lfloor ur\rfloor,x)/r=h_q(u)+o(1)$ locally uniformly in $u\ge0$ as $r\to\infty$. The functions are independent of the prime. In particular, if $n=\lceil\log_2p\rceil$ and $r/n\to c\in[1,2e^\gamma\ln2]$, then the log support per original bit tends to $c h_0(1/c)\ge1/5$ at every prime and generator in the family.
* At the endpoint $r=n$, **every** mask of $m$ sites in the cycle has at least $\exp((1/5-o(1))m)$ distinct ordinary subset sums. The error is uniform in the mask, including masks chosen after inspecting $p,x$. In fact every entropy changes under reduction from its complex cyclotomic value by at most $m(\ln r)^{-(2e^\gamma\ln2-2)+o(1)}$. Below a growing number of sites specified below, every binary equality agrees exactly with its native counterpart.
* At $r=n$ the entire cyclotomic binary collision partition survives exactly at every generator except on at most $X^{b/\ln2+o(1)}$ primes of the matched dyad $X=2^{r-1}$, where $b/\ln2<0.406$. More generally the first bound on signed coefficients allowing a genuinely new modular relation has a sharp asymptotic on typical progression primes, as given below.
* For any fixed $c>0$, including $c>2e^\gamma\ln2$, take $X=2^{r/c}$. On a proportion tending to one **within** the primes $X<p\le2X$, $p\equiv1\bmod r$, every generator has $H_q(n,x)/n\to c h_q(1/c)$ for $q=0,1,2$. The proportion of primes admitting the specified order in that dyad is asymptotic to $1/\varphi(r)$. These selected dyads and progressions have relative density zero among all primes.

Each $h_q$ is nondecreasing and $\ln2$-Lipschitz. At small and large relative widths the limits are

~~~math
       \lim_{u\downarrow0}\frac{h_q(u)}u=\ln2,\qquad
       b-O(1/u)\le h_q(u)\le b\quad (u\ge 2).
~~~

Consequently the log support per bit at $r=n$ has a limit in $[1/5,b]$. The exact value of $h_0(1)$ remains undetermined.

## The native profiles

Take a primitive complex root $\zeta_r$. Interpolate $H_q(m,\zeta_r)/r$ linearly at $u=m/r$. Adding one independent bit cannot decrease Rényi entropy, since convolution averages translates, and can increase it by at most $\ln2$, since the new value is an image of the old value paired with the bit. This gives a common Lipschitz constant.

On adjoining a new prime $\ell$, split the first $m$ positions modulo $\ell$. The lanes have lengths $\lfloor m/\ell\rfloor$ and $\lceil m/\ell\rceil$, and their sums have the distributions at primitive $r$th roots up to nonzero scalar factors. Conjugacy preserves all equalities. Their independent joint entropy is the sum of their entropies, and summing the lane outputs can only decrease it. Hence the interpolant for $r\ell$ is at most that for $r$ on the fine grid, and therefore everywhere since the coarse grid divides it. It follows that the interpolants decrease to a limit $h_q$, with uniform convergence on each compact interval by the common Lipschitz bound.

For $0\le u\le1$, the native Shannon lower bound for any set of distinct roots of unity gives $h_0(u)\ge h_1(u)\ge u/5$. The estimate for the largest atom of a prefix when $r/m\to\infty$ gives the small-$u$ limit for every $q$ by a diagonal choice of primorials, also using $H_0\le m\ln2$. [Native subset entropy for arbitrary distinct roots](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md) · [Maximal-atom estimate for short prefixes](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md)

Write $d=\varphi(r)$ and $L_r=(d/2)\sum_{\ell\mid r,\ \ell\ {\rm prime}}\ln\ell/(\ell-1)$. Along the primorials, $L_r/r\to b$ and $d/r\sim e^{-\gamma}/\ln\ln r$. For each fixed integer $B\ge1$, the native zonotope volume bound gives $H_0(Br,\zeta_r)\le L_r+d\ln(B+1)+\frac12\ln\binom rd=L_r+o(r)$. The bound for the native collision entropy of $B$ fair cycles gives $H_2(Br,\zeta_r)\ge L_r+(d/2)\ln B-O(r/B)$ with an absolute constant. Cauchy–Schwarz on two independent blocks gives $H_\infty(2Br,\zeta_r)\ge H_2(Br,\zeta_r)$. Passing to the limits at fixed $B$, then using monotonicity in $u$, gives the estimate at large $u$. [Zonotope bound](the-first-binary-and-gaussian-thresholds-at-primorial-orders.md#counting-ordinary-values-before-reduction) · [Collision estimate, equation (4)](../2026-12-09/the-sharp-entropy-profile-for-linear-orders-in-prime-binary-walks.md#the-exact-profile-after-any-diverging-number-of-logarithmic-windows)

## Transfer at every prime in the stated ranges

For any conductor $r$, let $\pi$ be the orthogonal projection onto the rational primitive Fourier subspace of dimension $d$ in the real regular representation of the cyclic group. Native equality of period coefficient vectors is equality under $\pi$. For an order-$r$ mark $x$, let $J$ be the projection of the integral kernel of scalar evaluation at $x\bmod p$. Its covolume is $p e^{-L_r}$ and $J/\rho$ is stable, where $\rho=\exp((\ln p-L_r)/d)$. Indeed the integral native kernel has covolume $e^{L_r}$, and the projected lattice inherits the cyclic shift, which acts rationally irreducibly on that subspace. The minimizing normalized determinant is attained on a shift-invariant span, so scaling to covolume one gives no sublattice of covolume below one. Distinct native endpoints above one modular endpoint belong to one translate of $J$. [Determinant, stability and translated lattice bound](the-binary-reaching-width-at-every-prime-of-primorial-order.md#a-fiber-bound-for-arbitrary-conductors-and-several-generators)

At $m\le Ur$ all coefficient vectors, after grouping positions by period, lie in a translated ball of radius $\lceil U\rceil\sqrt r/2$. Their projections satisfy the same bound. The translated lattice estimate there yields a fiber-size upper bound $K$ with

~~~math
             \ln K \le (L_r-\ln p)_+ +O_U\big(d\ln(2r/d)\big).
~~~

This is $o(r)$ uniformly over the specified primes when $\ln p\ge(b-o(1))r$. A deterministic map of maximal fiber size $K$ loses at most $\ln K$ of any Rényi entropy. This follows by the power-mean bounds on each fiber for $q\ne1$ and conditional entropy at $q=1$, including the support and peak comparisons at $0,\infty$. It proves the first transfer assertion.

For a mask of $m$ sites in one cycle, the centered radius improves to $\sqrt m/2$. Set $s^2=\rho^2/(6e\ln(2d))$. For a translated lattice in this ball, each of its points contributes at least $e^{-\pi m/(4s^2)}$ to its translated Gaussian mass. Poisson summation bounds the translated mass by the centered mass. The weakly stable Gaussian inequality for $J/\rho$ therefore gives

~~~math
  \ln K \le \frac{3\pi e}{2}\frac{m\ln(2d)}{\rho^2}
             -d\ln\big(1-(2d)^{-3}\big).
~~~

Moreover distinct native endpoints in a single fiber have difference of norm at least $\rho$ by rank-one stability. The difference of binary vectors on the mask has norm at most $\sqrt m$ before projection. Thus $K=1$ whenever $m<\rho^2$. For $r=n$ one has $\rho=(\ln r)^{e^\gamma\ln2-1/2+o(1)}$. Since $2e^\gamma\ln2>2$, the displayed bound loses $o(m)$ uniformly. Apply the native bound $H_1\ge m/5$ on this actual mask. The same conclusions with the corresponding exponent hold whenever $\ln p/r\to a>e^{-\gamma}$, since then $\rho=(\ln r)^{e^\gamma a-1/2+o(1)}$. [Stable Gaussian mass bound, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

## The first signed coefficient bound allowing a new relation

Fix $a>b$. On dyads with $\ln X/r\to a$ let $B_*(p,x)$ be the smallest integer $B\ge1$ for which there is a polynomial $V$ of degree less than $r$, integer coefficients of absolute value at most $B$, and $V(x)=0\bmod p$ but $V(\zeta_r)\ne0$. Then, for a proportion tending to one within $X<p\le2X$, $p\equiv1\bmod r$, simultaneously at all order-$r$ marks,

~~~math
     \frac{\ln B_*(p,x)}{\ln\ln r}\longrightarrow
             \lambda_*=e^\gamma a-\frac12 .
~~~

In particular the native and modular binary cubes on one cycle have precisely the same equality partition up to additive relations involving $B$ words on either side whenever $B<B_*(p,x)$: each sum of $B$ words has coefficients in $[0,B]$, and each signed coefficient vector with entries in $[-B,B]$ is a difference of two such sums.

For the proof, let $A_B$ denote the set of native values of positive digits from zero through $B$ on the full cycle. The signed differences of coefficient bound $B$ form a translate of $A_{2B}$. Its cardinality has logarithm at most

~~~math
          L_r+d\ln(2B+1)+\tfrac12\ln\binom rd .
~~~

Indeed in the integral power basis the translates of a unit cell at distinct endpoints fit inside $(2B+1)$ times the zonotope of the power columns. The zonotope volume is bounded by the square root of the number of maximal minors times the square root of their sum of squares, the latter equal to $e^{L_r}$. Each nonzero difference, as a single algebraic integer regardless of its number of representations, has norm at most $(rB)^d$ in absolute value. Consequently, at $B=\max(1,\lfloor(\ln r)^\lambda\rfloor)$ and fixed $0\le\lambda<\lambda_*$, the number of primes with even one scalar mark at which a new relation occurs is at most

~~~math
          X^{(b+e^{-\gamma}\lambda)/a+o(1)}.
~~~

The possible divisors of each norm cost at most $d\ln(rB)/\ln X$, and the displayed exponent is strictly less than one. The progression has $X^{1-o(1)}$ primes by Siegel–Walfisz. In the opposite direction, for every fixed $\lambda>\lambda_*$ the sharp native volume lower bound at $B=\lceil(\ln r)^\lambda\rceil$ gives $\ln|A_B|=(b+e^{-\gamma}\lambda+o(1))r>\ln(2X)$. A native pair therefore merges at every such prime and every mark, with signed coefficients of size at most $B$. Taking $\lambda$ on the two sides proves the limit in relative probability. A diagonal choice gives a relative density-one family on which it holds uniformly over all the marks. [Sharp native count for growing digit boxes](the-first-binary-and-gaussian-thresholds-at-primorial-orders.md#counting-ordinary-values-before-reduction)

## Density within the progressions at any fixed order ratio

Let $X=2^{r/c}$ with fixed $c>0$. Siegel–Walfisz gives $(1+o(1))X/(\varphi(r)\ln X)$ primes $X<p\le2X$ congruent to one modulo $r$, since $r=O_c(\ln X)$. The proportion among all primes in the dyad is thus asymptotic to $1/\varphi(r)$. The union of these prime sets over the growing primorials has relative density zero among all primes: the dyads grow by factors tending to infinity, each whole dyad contributes $o(X/\ln X)$, and this bound suffices at any intermediate cutoff at least $X$. [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chap-errorbounds2.html)

Only two original widths $m=\lceil\log_2p\rceil$ are possible in one such dyad. For each, let $A$ be the set of distinct native values, so $|A|\le2^m\le4X$. For two different native values $\beta,\beta'$ their difference has nonzero integer norm of absolute value at most $m^d$, by the embedding triangle inequality. Summed over the dyadic primes, the number of scalar order-$r$ marks at which they agree is at most $d\ln m/\ln X$. Each such mark gives a separate degree-one prime ideal dividing the difference. This bound is uniform over pairs.

For a chosen native probability law $w$ on $A$, write $N_{p,x}(\beta)$ for the number of native values above the image of $\beta$. Sum $\sum_\beta w(\beta)(N_{p,x}(\beta)-1)$ over all primes and all marks. The total is at most $|A|d\ln m/\ln X$. Dividing by the number of progression primes shows that the mean over primes of the **sum** over marks is $O_c(r^2\ln r)$, using $\varphi(r),d\le r$. With relative probability $1-o(1)$ all marks simultaneously have $\sum_\beta w(\beta)N_{p,x}(\beta)\le r^4$. Use $w$ uniform on $A$ and then the native fair law. In the former case Cauchy–Schwarz gives image size at least $|A|/r^4$. In the latter the Shannon entropy lost is at most $\sum_\beta w(\beta)\ln N_{p,x}(\beta)\le4\ln r$.

For collision entropy average the indicator of equality at a mark over **two independent fair words**, restricting to distinct native outputs. The total over primes and marks is at most $d\ln m/\ln X$. With relative probability $1-o(1)$ the modular collision probability at every mark exceeds the native one by at most $r^4/X$. The native collision probability is at least $2^{-m}\ge1/(4X)$, so the loss in collision entropy is $O(\ln r)$ as well. Intersecting these events for the two widths proves the density assertion for $q=0,1,2$. This comparison at arbitrary fixed $c$ concerns typical primes within the progression. It supplies no uniform positive lower bound for every high-order multiplier on a density-one set of all primes. [Published finite-field equivalence, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)
