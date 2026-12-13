# Moderate deviations for fixed arcs on genuine power lists

Fix $`0<a<1`$. Take $`m`$ distinct powers of any nontorsion algebraic unit and sample a Haar additive character on its power order. At each position choose a circle arc of length $`a`$, with arbitrary centers. Write $`N`$ for the number of visits. Uniformly in the unit, its degree, the positions and the centers, if $`m\to\infty`$ and

```math
             z\longrightarrow\infty,\qquad
             z=o\big((\ln m/\ln\ln m)^{1/8}\big),
```

one has, for either sign,

```math
  \lim \frac{1}{z^2}\ln\Pr\{\,\pm(N-ma)\ge z\sqrt{ma(1-a)}\,\}=-1/2.      \tag{1}
```

The same conclusion holds for uniform frequency on every retained prime power list of the original binary width, on any mask of $`m`$ sites. In particular (1) applies to the fixed arc $`|\cos(\pi t)|\le1/4`$. The estimate has no degree or Mahler-measure loss in its exponent. Its deviation size is $`z\sqrt m`$. The fixed deficit of order $`m`$ required for the full Mahler gap lies beyond this range. [Fixed linear deficit and the Mahler gap](poisson-counts-for-small-fourier-factors-of-a-prime-binary-word.md#the-exponential-rate-in-a-fixed-arc)

More generally split the sites into a fixed number $`r`$ of disjoint masks with $`m_i\ge\eta m`$ for a fixed $`\eta>0`$. Each may be a macroscopic time block. For the vector $`X`$ with components $`(N_i-m_i a)/\sqrt{m_i a(1-a)}`$, the laws of $`X/z`$ have Gaussian moderate deviations at speed $`z^2`$. Explicitly, for closed $`F`$ and open $`O`$ in $`\mathbb R^r`$,

```math
 \limsup z^{-2}\ln\Pr(X/z\in F)\le-\inf_{x\in F}\|x\|^2/2,\qquad
 \liminf z^{-2}\ln\Pr(X/z\in O)\ge-\inf_{x\in O}\|x\|^2/2.               \tag{2}
```

## Counting the relations needed for moments of growing order

Choose $`k=\lfloor c(\ln m/\ln\ln m)^{1/4}\rfloor`$ with a sufficiently small absolute $`c>0`$ and $`L=\lceil e^{k^2}\rceil`$. Then $`z^2=o(k)`$. For a site $`j`$, let $`g_j`$ be the Fejér convolution through degree $`L`$ of its centered arc indicator. It has mean zero, modulus at most one and variance $`v_L`$ independent of the translation. Fourier coefficients of an arc at integer harmonic $`b\ne0`$ have modulus at most $`1/(\pi|b|)`$. Parseval and the multiplier $`(1-|b|/(L+1))_+`$ show that the squared approximation error is $`O(1/L)`$, and $`v_L\to a(1-a)`$.

Let $`Y_i`$ be the sum of the $`g_j`$ on mask $`i`$ divided by $`\sqrt{m_i v_L}`$. Any two distinct powers are rationally independent, since a rational power ratio would be a rational algebraic unit and hence $`\pm1`$. Their character phases are consequently independent Haar. Thus $`Y`$ has mean zero and covariance the identity. Pairwise independence applied to the centered one-site approximation errors, including the change of normalization, gives $`\mathbb E\|X-Y\|^2=O_{r,a}(1/L)`$ on the native torus.

Compare the moments of $`Y`$ to those of a vector $`Y'`$ with an independent uniform circle phase at each distinct site, using the same functions and normalization. Expand a given mixed moment of order $`j\le k`$ over its $`j`$ site labels and then over their nonzero Fourier harmonics of modulus at most $`L`$. Fix the partition of the labels by equality of positions and the harmonic at each label. At $`z_0`$ distinct sites the aggregate harmonic is zero. Each of these sites occurs at least twice. Let $`u`$ be the number of remaining sites. If $`u=0`$, the native and independent expectations of this term agree. Otherwise the independent expectation is zero. By orthogonality the native expectation can survive only if the $`u`$ distinct powers with their prescribed nonzero coefficients sum to zero.

Partition such a zero sum into $`s`$ nonempty minimal vanishing subsums. Minimality uses the prescribed coefficients. Their respective sizes $`\ell_1,\ldots,\ell_s`$ satisfy $`\ell_h\ge3`$ by pairwise rational independence. For a fixed group of $`\ell`$ terms divide by the term at its first label. The ratios at the other labels solve a nondegenerate unit equation in $`\ell-1`$ variables in the multiplicative group $`\langle\alpha\rangle^{\ell-1}`$ of rank $`\ell-1`$. Amoroso and Viada's bound gives at most $`B_\ell=(8\ell)^{8\ell^5}`$ solutions. Each ratio determines its exponent difference because $`\alpha`$ is nontorsion. After fixing its pivot, the group therefore has at most $`B_\ell`$ possibilities. This estimate is uniform in the prescribed coefficients. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

For fixed harmonics and both specified partitions, the unconstrained sites and the group pivots give at most $`m^{z_0+s}\prod_h B_{\ell_h}`$ choices in total. The mask normalization costs at most $`(C_{a,\eta}/\sqrt m)^j`$ and the Fourier coefficients have modulus at most one. Since $`j\ge 2z_0+\sum_h\ell_h`$, the deficit in powers of $`m`$ satisfies

```math
                j/2-z_0-s\ge\tfrac12\sum_h(\ell_h-2).
```

For sufficiently small absolute $`c`$ one has $`B_\ell\le m^{(\ell-2)/8}`$ simultaneously for $`3\le\ell\le k`$. Indeed $`\ell/(\ell-2)\le3`$ and $`k^4\ln(8k)\ll c^4\ln m`$. Thus the nonempty collection of groups contributes at most $`C_{a,\eta}^j m^{-3\sum_h(\ell_h-2)/8}\le C_{a,\eta}^j m^{-3/8}`$. The two partitions and the harmonic choices together have at most $`k^{2k}(2L)^k`$ possibilities. Its logarithm is $`O(k^3+k\ln k)=o(\ln m)`$. This bounds the absolute native-to-independent mixed moment difference by $`m^{-3/8+o(1)}`$ uniformly through degree $`k`$.

For $`Y'`$, distinct sites are independent. Its first two cumulants match those of a standard Gaussian vector $`G`$. For a mixed joint cumulant of order $`3\le j\le k`$, only terms using a single site can survive. The moment-partition formula bounds each unnormalized cumulant there by $`j^j j!`$, since all observables have modulus at most one. The normalized mixed cumulant therefore has modulus at most

```math
                  m^{1-j/2}(C_{a,\eta}j^2)^j\le m^{-(j-2)/4}.           \tag{3}
```

In the moment-cumulant expansion, pair partitions agree with the Gaussian and every other nonzero term has a block of size at least three, costing at least $`m^{-1/4}`$ in decay. The at most $`k^k`$ partitions yield a total error of $`m^{-1/4+o(1)}`$. Combining the two comparisons, every mixed moment through degree $`k`$ at $`Y`$ differs from its Gaussian moment by at most $`m^{-1/5}`$ eventually, uniformly in the data.

## A polynomial tilt gives both tails

Put $`b=\lfloor k/4\rfloor`$. For a unit vector $`v\in\mathbb R^r`$ and $`t=uz`$ with fixed $`u>0`$, set

```math
                    P_t(y)=(1+t\langle v,y\rangle/(2b))^{2b}.
```

This polynomial is nonnegative even on its negative branch. Its coefficient one-norm is at most $`e^{\sqrt r t}`$. Multiplication by $`\|y-tv\|^2`$ costs at most $`C_r(1+t)^2`$ and the degree remains at most $`k`$. By the mixed moment estimate the expectations of each of these two polynomials at $`Y`$ and $`G`$ differ by $`o(1)`$ in absolute value.

For the Gaussian, writing $`w=\langle v,G\rangle`$, one has

```math
 \ln\mathbb E P_t(G)=t^2/2+o(t^2),\qquad
 \frac{\mathbb E[\|G-tv\|^2P_t(G)]}{\mathbb E P_t(G)}=o(t^2).           \tag{4}
```

Here $`t^2=o(b)`$. For the lower normalization integrate over $`|w-t|\le1`$, where $`\ln P_t=t w+O(t^4/b)=tw+o(t^2)`$. On $`w\ge-2b/t`$ the bound $`P_t\le e^{tw}`$ gives the upper normalization. It also bounds the integral of $`(w-t)^2P_t`$ on $`|w-t|\ge\epsilon t`$ there by $`O((1+t)^2 e^{t^2/2-c_\epsilon t^2})`$, by completing the square. On $`w<-2b/t`$, use $`P_t\le e^{t|w|}`$. Since $`b/t\gg t`$, Gaussian integration makes this whole part, including the quadratic weight, at most $`e^{-c(b/t)^2}`$. Orthogonal coordinates contribute their usual finite second moment. On the remaining region the longitudinal squared displacement is at most $`\epsilon^2t^2`$. Divide by the lower normalization and let $`\epsilon\downarrow0`$ to obtain (4). The absolute moment comparisons give both assertions also for $`Y`$.

For the upper bound, on $`\langle v,Y\rangle\ge t`$ the tilt is at least $`(1+t^2/(2b))^{2b}=\exp(t^2+o(t^2))`$. Thus this probability is at most $`\exp(-t^2/2+o(t^2))`$. A fixed finite net of directions bounds the probability of $`\|Y\|/z`$ exceeding any positive level. Refine the net to get the upper bound of (2), since the rate depends only on radius.

For the lower bound, any open set containing $`uv`$ with $`u>0`$ contains a sufficiently small ball about that point. Under the probability with density $`P_t(Y)/\mathbb E P_t(Y)`$, the ball $`\|Y-tv\|<\epsilon t`$ has mass tending to one by (4) and Markov's inequality. On this ball, $`P_t(Y)\le\exp((1+\epsilon)t^2)`$ for any fixed $`0<\epsilon<1`$. Returning to the original law gives probability at least $`\exp(-(1/2+\epsilon)t^2+o(t^2))`$. Let $`\epsilon\downarrow0`$ within the open set. At the origin the unweighted covariance bound suffices. This proves both moderate-deviation inequalities for $`Y`$ using moments only through the verified order $`k`$.

## Returning to the exact arc indicators

On the native torus $`\Pr(\|X-Y\|>\delta z)\le C/(L\delta^2z^2)`$ for every fixed $`\delta>0`$. Its logarithm divided by $`z^2`$ tends to $`-\infty`$. On the prime cycle use the coupling of the entire hard-indicator record to the native one. Changing the normalized vector by $`\delta z`$ requires at least $`c_{r,a,\eta}\delta z\sqrt m`$ mismatches. The expected number is $`O(1/\sqrt{\ln n})`$ throughout the original $`n`$-site record. Markov's inequality gives probability $`O_{r,a,\eta}(1/(\delta z\sqrt{m\ln n}))`$, whose logarithm divided by $`z^2`$ also tends to $`-\infty`$. Enlarging closed sets and shrinking open balls by $`\delta`$, then letting $`\delta\downarrow0`$, transfers (2) to both hard-indicator laws. The scalar half-lines and their interiors give (1). [Full-record coupling, equation (1)](coupling-the-whole-prime-arc-record-to-the-native-torus.md)

## A width-independent upper bound at a fixed linear deficit

For fixed $`0<a<1`$ and $`\delta>0`$, the native and retained prime laws on any mask of $`m`$ sites satisfy

```math
                \Pr(|N-ma|\ge\delta m)\le C_{a,\delta}
                                      \exp(-c_{a,\delta}\sqrt m).         \tag{5}
```

This holds for arbitrary site-dependent arc centers. For the Fourier arc in (1), combine (5) with the height-dependent bound to put $`\max(\sqrt m,m\ln M)`$ in the exponent at the threshold $`m/7`$. The square-root term still falls short of a positive linear rate.

To prove (5), first partition the sites into at most $`C\sqrt m`$ dissociated sets, meaning that each set has no nontrivial signed relation with coefficients in $`\{-1,0,1\}`$. Every subset of $`s`$ sites satisfies the span-independent collision entropy bound $`-\ln\Pr(S=S')\ge c\sqrt s\ln(2s)`$ for independent fair binary sums. The native statement allows any mask of integer exponents. At the prime the general bound applies since retention gives multiplicative order at least the original binary width $`n`$. Equivalently here one may use the native bound directly because all binary differences of original width lift by retention. Let $`b`$ be the size of a maximal dissociated subset in these $`s`$ sites. Every site is a signed sum of the chosen $`b`$ elements, by maximality. All binary sums of the $`s`$ sites consequently have coordinate representations in $`[-s,s]^b\cap\mathbb Z^b`$. Their support has size at most $`(2s+1)^b`$, while Cauchy–Schwarz bounds it below by the inverse collision probability. It follows that $`b\ge c'\sqrt s`$. Removing this subset reduces the square root of the remaining size by at least $`c'/2`$. Iteration gives the claimed partition. [Span-independent collision entropy on every mask, equation (1)](../2026-12-09/a-span-independent-fair-entropy-bound-for-sparse-power-masks.md)

Write $`y_j`$ for the site phase, and $`K\le C\sqrt m`$ for the number of partition classes. Fix any harmonic $`l\ne0`$, also nonzero modulo $`p`$ at the prime. For arbitrary real angle shifts $`u_j`$ and $`X_j=\cos(2\pi l y_j+u_j)`$, convexity gives $`e^{tX_j}\le\cosh t+X_j\sinh t`$. On one dissociated class $`B`$, every nonconstant term in the product of these affine factors has average zero by character orthogonality. The common nonzero multiplier $`l`$ preserves dissociation. Thus $`\mathbb E e^{t\sum_{j\in B}X_j}\le e^{|B|t^2/2}`$. Applying Hölder over the $`K`$ classes proves

```math
                   \mathbb E\exp\left(t\sum_j X_j\right)
                             \le\exp(Km t^2/2).
```

Choose real trigonometric majorants and minorants of a reference arc whose means differ from $`a`$ by less than $`\delta/2`$. They exist by first bounding the indicator by continuous piecewise linear functions differing in integral by less than $`\delta/4`$, then making uniform trigonometric approximations and shifting by their errors. Translate these polynomials to the prescribed centers. A deviation of size $`\delta m`$ forces some real harmonic sum to exceed $`c_{a,\delta}m`$ in absolute value by the triangle inequality. The finite list of harmonics is nonzero modulo all sufficiently large primes. The exponential moment estimate and a finite union bound give (5), increasing the constant to cover the bounded widths at the remaining primes. [Cosine estimate and the complementary height-dependent bound](poisson-counts-for-small-fourier-factors-of-a-prime-binary-word.md#the-exponential-rate-in-a-fixed-arc)
