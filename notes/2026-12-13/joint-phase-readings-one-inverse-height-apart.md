# Joint phase readings one inverse height apart

Suppose that $`\alpha_i=e^{H_i}`$ are Salem numbers with $`H_i\downarrow0`$. Such a sequence would disprove Lehmer's conjecture. Put $`k_i=\lfloor1/H_i\rfloor`$. At this stride the following limit is forced on **any** invariant measures $`\nu_i`$ for the toral automorphisms dual to multiplication by $`\alpha_i`$ on $`\mathbf Z[\alpha_i]`$. Suppose their metric entropies satisfy $`h_{\nu_i}/H_i\to\lambda`$. Under $`\nu_i`$ form the stationary two-sided sequence of phases $`(\chi(\alpha_i^{k_i j}))_{j\in\mathbf Z}`$. Every subsequential weak limit $`\sigma`$ satisfies

```math
                       \sigma\ \ge\ \lambda\,m_{\mathbf T}^{\otimes\mathbf Z}.
                                                                         \tag{1}
```

Thus a fraction at least $`\lambda`$ of the limiting process is the law of independent uniform circle readings. If the limiting law is ergodic and $`\lambda>0`$, it equals that product law, by extremality among shift-invariant probabilities. The coefficient is sharp. Take $`\nu_i`$ equal to the mixture of Haar with weight $`\lambda`$ and the fixed point zero with weight $`1-\lambda`$. Entropy is affine and Haar entropy is $`H_i`$. For every nonzero integer vector of fixed length its Fourier frequency on the sampled coordinates is eventually nonzero, as proved below. The Haar component therefore converges to product Haar, and the other component stays fixed at zero.

## A block test at an explicit stride

For fixed $`r`$, at time $`j`$ read the $`r`$ phases at exponents $`j,j+k,\ldots,j+(r-1)k`$, suppressing the source index. For every fixed finite collection of nonzero integer harmonics $`v`$ on $`\mathbf T^r`$, there are constants $`0<c<C`$ such that eventually

```math
                 c\le |P_v(\alpha^k)|\le C,\qquad
                     P_v(t)=\sum_{\ell=0}^{r-1}v_\ell t^\ell .          \tag{2}
```

Indeed $`\alpha^k\to e`$, which is transcendental. The constants may depend on the entire finite list. This controls every Fourier mode of a fixed multivariate polynomial in the same expanding real embedding; in particular no two fixed coordinates are being assumed probabilistically independent.

For a continuous test $`0\le f\le1`$ on $`\mathbf T^r`$ with product Haar mean $`a>0`$, let $`S_n`$ be its sum over $`n`$ consecutive time origins. For $`0<b<a`$ we get

```math
             \liminf\frac{-\ln\Pr(S_n\lt bn)}{nH}\ \ge\ 1-b/a.             \tag{3}
```

This holds for native Haar when $`nH/\ln(1/H)\to\infty`$, and at every reducing prime for $`n=\lceil\log_2p\rceil`$ under $`d\ln(2n)=o(nH)`$, $`d=\deg\alpha`$. It also holds for indicators admitting continuous minorants with means arbitrarily close to their product Haar mean, including complements of half-open boxes, uniformly in their translations.

To prove (3), take a trigonometric minorant with mean greater than $`a-\epsilon/2`$. A cell of occupancy at most $`a-\epsilon`$ exhibits some nonconstant Fourier harmonic with absolute cell mean bounded below by a fixed positive number. For translated tests there may be an additional phase coefficient of modulus one at each site. Use cells of $`L=\lceil1/H\rceil`$ sites and blocks of $`D=KL`$ sites, with $`K`$ the least integer such that $`2C e^{HL}/(e^{HD}-1)<c(e^H-1)`$. Then $`HD\sim\ln L`$. If the full average is below $`b`$, one common cell offset has occupancy below $`a-\epsilon`$ in at least the fraction $`1-(b+o(1))/(a-\epsilon)`$ of all complete blocks.

Fix these blocks and their witnessing harmonics. Sample one position in their indicated cell in each block, giving a sum of terms $`P_{v_i}(\alpha^k)\alpha^{iD+t+u_i}`$, where $`t`$ is the cell offset and $`0\le u_i<L`$. By (2) the gap at the highest differing position dominates all earlier differences exactly by the choice of $`D`$. This supplies $`L^s`$ distinct native endpoints in $`s`$ selected blocks. The differences have degree below $`n+(r-1)k`$ and coefficient one-norm $`O_f(n)`$. Their nonzero norms are less than $`p`$ at the stated prime widths because $`(r-1)kH=O_r(1)`$ and $`d\ln(2n)=o(nH)`$. Thus the endpoints are also distinct at the prime. The product of the selected cell means has squared norm averaging $`L^{-s}`$, including phase coefficients of modulus one. Summing over the choices of witnesses loses $`o(nH)`$ in the log. Sending $`\epsilon\downarrow0`$ proves (3). [Full one-coordinate block argument](the-sharp-cost-of-too-few-arc-visits-at-a-salem-reduction.md#one-fourier-frequency-per-selected-block)

To derive (1), use the native empirical-measure lower bound at each fixed source. Any neighborhood of $`\nu_i`$ has lower log probability per site at least $`h_{\nu_i}-H_i`$ in the long-width limit. Apply it to the open condition that the empirical $`f`$-mean is less than $`b`$ whenever the $`\nu_i`$-mean is strictly less than $`b`$. Along a weak limit, if $`\int f\,d\sigma<a`$, take $`b`$ down to that integral in (3), taking the width limit at each source first. This gives $`\int f\,d\sigma\ge\lambda a`$. It already holds when the integral is at least $`a`$. The conclusion applies to every continuous nonnegative cylinder test by rescaling and stationarity. Uniform approximation by cylinder functions on the compact product gives (1). [Native empirical-measure principle](the-lower-tail-rate-for-an-arc-at-reductions-of-a-unit.md#the-exact-rate-at-a-fixed-source) · [Yamamoto's group-automorphism theorem](https://doi.org/10.1090/S0002-9939-09-09937-7)

## A covering number with a growing number of observed bits per site

At the same prime widths partition each phase into $`q\ge2`$ equal arcs. At each time $`j<n`$ record the entire $`r`$-tuple at spacing $`k`$ as one symbol, counting an error if any entry differs. Let $`C_n`$ be the fewest Hamming balls of radius $`\lfloor bn\rfloor`$ that cover the records of a fixed positive fraction of the seeds. For $`r`$ fixed and $`0<b<1-q^{-r}`$,

```math
                 \frac{\ln C_n}{nH}\ \longrightarrow
                                  1-\frac{b}{1-q^{-r}} .                 \tag{4}
```

Indeed the complement of a specified symbol is the complement of a translated box of product volume $`q^{-r}`$. Apply (3) to bound every ball. In the other direction choose suffix length $`s=\lfloor\lfloor bn\rfloor/(1-q^{-r})\rfloor`$. Recording the first $`n-s`$ symbols uses phases only up to exponent $`n-s+(r-1)k-1`$. The number of scalar prefixes up to there is at most $`\exp[(n-s+(r-1)k)H+O_q(d\ln(2n))]`$ by the torus chamber count. There are $`q^r`$ possible constant suffix symbols, one of which covers the suffix within the allowed errors. If centers must be observed, a maximal separated subset of each prefix class needs at most $`q^r(s+1)`$ centers by the elementary Plotkin bound. These upper bounds cover every seed. [Prefix and observed-center bounds](the-sharp-cost-of-too-few-arc-visits-at-a-salem-reduction.md#how-many-words-cover-the-observed-phase-records)

If $`r\to\infty`$ and $`rk=o(n)`$, then for every fixed $`0<b<1`$ the limit in (4) is $`1-b`$. For the lower bound, matching the whole tuple requires matching its first $`r_0`$ entries. Use (4)'s ball bound for fixed $`r_0`$ and send $`r_0`$ to infinity. For the upper bound store the first $`n-\lfloor bn\rfloor`$ tuple symbols exactly and choose one observed completion per prefix. The extra $`(r-1)k`$ scalar phases cost $`o(nH)`$. This again covers every record with observed centers. The rate is measured relative to $`H`$; this calculation does not bound $`H`$ away from zero.
