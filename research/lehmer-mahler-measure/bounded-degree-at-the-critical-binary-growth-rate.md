# Bounded degree at the critical binary growth rate

Write $`S_n(x)`$ for the binary sums of the powers $`1,x,\ldots,x^{n-1}`$ and $`s_n(x)=|S_n(x)|`$. For a nontorsion algebraic unit $`\alpha`$ put $`q(\alpha)=\lim_n s_n(\alpha)^{1/n}`$, which is the infimum of the finite ratios $`s_n(\alpha)^{1/n}`$ by concatenation. Let $`q_*`$ be the infimum of $`q(\alpha)`$ over these units, and put $`h_*=\log q_*`$.

A unit of degree $`d\le n`$ satisfies

```math
 s_n(\alpha)\ge (3/2)^d q(\alpha)^{n-d}.                         \tag{1}
```

Consequently for any fixed $`K\ge1`$, all units with $`s_n(\alpha)\le Kq_*^n`$ at sufficiently large widths come from a finite list of **exact minimizers** $`q(\alpha)=q_*`$. The list may be empty. In the prime field, at width $`n=\lceil C\log p\rceil`$ with $`C h_*<1/2`$, the number of high-order multipliers satisfying $`s_n(x)\le Kq_*^n`$ is bounded independently of $`p`$ on density-one primes. Both assertions allow every fixed factor $`K`$.

## Counting the ways to split two binary masks

Let $`v_1,\ldots,v_k`$ belong to any abelian group and assume that the $`2^k`$ values $`b(u)=\sum_i u_i v_i`$ for $`u\in\{0,1\}^k`$ are distinct. Call their set $`B`$. For any finite nonempty sets $`A,D`$ in the same group,

```math
 (3/2)^k|A+B+D|\le |A+B|\,|B+D|.                                \tag{2}
```

For each $`w\in A+B+D`$ fix one representation $`w=a+b(u)+c`$ with $`c\in D`$. For each binary mask $`v`$, split the two masks $`u,v`$ between two outputs, exchanging the bits independently at each position where they differ. This gives $`2^{d_H(u,v)}`$ distinct pairs in $`(A+B)\times(B+D)`$ with sum $`w+b(v)`$. Distinct splittings have distinct first binary values by the hypothesis. The sum of these counts over $`v`$ is $`3^k`$ for each $`w`$. Conversely a pair and the mask $`v`$ determine $`w`$ by subtraction. They arise at most once for that mask, since the representation for $`w`$ was fixed. This proves (2). Any dissociated sublist of a larger shared block may also be used by assigning its other positions to one of the outer sets and then enlarging the other factor on the right.

For two consecutive windows of lengths $`a,b\ge k`$ sharing $`k`$ positions, (2) gives $`s_{a+b-k}(x)\le (2/3)^k s_a(x)s_b(x)`$ whenever the shared positions have independent binary sums. For a degree-$`d`$ unit the first $`d`$ powers are linearly independent over the rationals. Repeatedly join length-$`n`$ windows with overlap $`d`$. For $`n>d`$ the resulting inequality is

```math
 s_{d+j(n-d)}(\alpha)\le (3/2)^d\bigl(s_n(\alpha)/(3/2)^d\bigr)^j
 \qquad(j\ge1).
```

Taking $`j`$th roots and going to the limit proves (1). For $`n=d`$ one has $`s_n=2^d`$ directly. This proof also gives the following statement entirely in $`\mathbb F_p`$. If $`T\ge n>k`$ is a width with full coverage and the first $`k`$ positions have distinct binary sums, put $`j=\lceil (T-k)/(n-k)\rceil`$. Then $`s_n(x)\ge (3/2)^k (p/(3/2)^k)^{1/j}`$. [Full factor for unimodular configurations and the one-digit improvement](when-shared-binary-powers-give-the-full-overlap-factor.md)

## A finite list at each fixed factor

The number $`q_*`$ is less than $`3/2`$. For instance, the plastic number is the real root $`\beta`$ of $`X^3-X-1`$. Its other two conjugates have modulus $`\beta^{-1/2}<1`$. In the embedding lattice of $`\mathbb Z[\beta]`$ the words lie in a box of length $`O(\beta^n)`$ along the expanding coordinate and bounded width in the other two directions. Counting translates of a fixed fundamental domain gives $`s_n(\beta)=O(\beta^n)`$ and hence $`q_*\le\beta<4/3`$. The degree-ten Salem number gives the stronger $`h_*<\log(1.176281)`$ by the same box argument, with polynomial growth in the unit-modulus coordinates. [Degree-ten example and binary rate](counting-small-binary-supports-at-a-fixed-positive-exponent.md#the-critical-exponent-of-the-logarithmic-count)

For $`K`$ fixed and $`n`$ large a candidate must have $`d<n`$, since $`d\ge n`$ gives $`s_n=2^n`$. From (1) and $`q(\alpha)\ge q_*`$,

```math
 d\le \frac{\log K}{\log(3/2)-h_*}.                                \tag{3}
```

Also $`s_n<2^n`$ supplies a polynomial relation with coefficients in $`\{-1,0,1\}`$. At a conjugate of modulus at least two its leading term would strictly dominate all the others. Every conjugate thus has modulus less than two. The bounded degree and the elementary symmetric coefficient bounds give a finite list of monic integer polynomials. Each member with $`q(\alpha)>q_*`$ eventually violates $`s_n(\alpha)\le Kq_*^n`$, since $`s_n(\alpha)\ge q(\alpha)^n`$. This proves the assertion about exact minimizers. In particular, if the infimum is unattained, $`\min_\alpha s_n(\alpha)/q_*^n\to\infty`$. If $`q_*=1`$ then every fixed nontorsion unit has $`q(\alpha)>1`$, for example by taking widely spaced powers at an expanding conjugate. These alternatives do not give a positive lower bound on $`h_*`$.

## Prime-field census at the critical rate

Fix $`C>0`$ with $`\delta_*=Ch_*<1/2`$ and $`n=\lceil C\log p\rceil`$. Eligibility means multiplicative order at least $`(\log_2p)^2`$. Fix $`K\ge1`$. On density-one primes, all eligible $`x`$ with $`s_n(x)\le Kq_*^n`$ are exactly the distinct reduced roots of polynomials in a finite list of rate-$`q_*`$ units whose **native** size at this width is at most $`Kq_*^n`$. In particular their total count in $`\mathbb F_p^\times`$ is $`O_K(1)`$. The same count bound applies to the smaller threshold $`Kp^{\delta_*}`$.

Choose a fixed exponent $`\delta_*<\delta'<\min(1/2,C\log 2)`$. Every candidate eventually has size $`m\le p^{\delta'}`$. On density-one primes the prime-field lifting estimate gives each such candidate a nontorsion algebraic unit with a reduced root $`x`$ and native support of size at most $`2m`$. The pointwise factor two follows by testing the extra collision probability of uniformly sampled distinct native values against $`1/(2p^{\delta'})`$ when the native size exceeds $`2m`$. Apply (3) at $`2K`$ and the finite-list argument above. [Pair-norm estimate with a pointwise factor](one-shared-digit-in-binary-subset-sums.md#the-prime-field-count-at-its-critical-exponent)

For every remaining polynomial on the fixed list, its native size is $`\exp(nh_*+o(n))`$. Across $`X<p\le2X`$ choose one binary representative per value at each of the $`O_C(1)`$ possible widths. The norms of the nonzero pair differences have log absolute value $`O_P(n+\log n)`$. In total they exclude at most $`X^{2\delta_*+o(1)}`$ dyadic primes. At the other primes all equalities and inequalities transfer at each root. Pairwise resultants separate distinct polynomials after finitely many exceptions. Norms of $`\alpha^i-1`$ for $`i\le(\log_2(2X))^2`$ discard $`O_P((\log X)^4)`$ primes and ensure all roots are eligible. This proves the census in both directions, with the exact native threshold $`Kq_*^n`$. When $`h_*=0`$, the count is already zero for all large primes since each new nonzero digit increases a proper support by at least one.

There is a quantitative version for any prescribed $`K=K(p)\to\infty`$ with $`\log K=o(\log p)`$. On density-one primes the count of eligible multipliers with $`s_n(x)\le Kq_*^n`$ is at most

```math
 K^{\theta+o(1)},\qquad
 \theta=\frac{I^{-1}(h_*)}{2(\log(3/2)-h_*)},\qquad
 I(H)=v\,\mathop{\mathrm{arctanh}}v-H,\quad v=\sqrt{1-e^{-2H}}.     \tag{4}
```

The inverse uses $`I(0)=0`$. Indeed the same lifting estimate and (1) give degree at most $`\log(2K)/(\log(3/2)-h_*)`$, and the native rate satisfies $`\log q(\alpha)\le h_*+\log(2K)/n`$. The word-atom bound gives $`I(\log M(\alpha))\le\log q(\alpha)`$. Thus the log Mahler measures are at most $`I^{-1}(h_*)+o(1)`$. This cap is strictly below the log of the plastic number. For example $`I(1/4)>\log(1.176281)`$ and $`1/4<\log\beta`$. To see the first inequality directly use $`v\,\mathop{\mathrm{arctanh}}v\ge v^2+v^4/3`$ at $`v^2=1-e^{-1/2}`$. Apply the Dubickas–Konyagin bound at a fixed log cap just above $`I^{-1}(h_*)`$, then decrease the cap after taking the upper limit. The number of degree-$`d`$ candidates is at most the cap on the multiplicative measure raised to $`d(1/2+o_d(1))`$. Summing degrees and including up to $`d`$ roots per polynomial costs $`K^{o(1)}`$. This proves (4), also when $`h_*=0`$ by letting the positive log cap tend to zero. [Word-atom inequality](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Dubickas–Konyagin, Theorem (ii)](https://doi.org/10.4064/aa-86-4-325-342)

In particular the exponent in (4) is less than $`0.38`$. To bound it with rational margins, $`h_*<0.1624`$ and $`\log(3/2)>0.4054`$. At $`H=0.184`$, the degree-six Taylor upper bound for $`e^{-2H}`$ gives $`v^2>0.30788`$. Keeping the first five terms of $`v\,\mathop{\mathrm{arctanh}}v`$ gives $`I(0.184)>0.1628`$. Hence $`\theta<0.184/(2(0.4054-0.1624))=92/243`$. Taking $`K=(\log p)^{5/2}`$ therefore gives $`o(\log p)`$ exceptional multipliers across the whole prime field, with no upper cutoff on their multiplicative orders. The exponent in the underlying support threshold is still $`C h_*`$.

The same pair-norm argument yields the exact native partitions at these moving thresholds. On each dyad the maximum allowed $`\log K`$ is $`o(\log X)`$. There are $`X^{o(1)}`$ candidate polynomials by the preceding degree and measure estimates. Restrict at each width to those with native size at most twice the maximum threshold on the dyad. They have $`X^{\delta_*+o(1)}`$ representatives per polynomial, and pair norms with log magnitude $`O(d\log n+n\log M)`$. Hence the total number of excluded primes is $`X^{2\delta_*+o(1)}`$. Distinct candidate polynomials have resultants of log magnitude $`O(n^2+n\log n)`$, so on discarding a further $`X^{o(1)}`$ primes their root sets are disjoint. For each nontorsion polynomial the same short-order norms as above have total log magnitude polynomial in $`\log X`$, uniformly under the degree and measure caps. All surviving roots are therefore eligible. Conversely any native polynomial meeting the threshold satisfies the same degree and measure bounds and was eligible for inclusion in the list.

## Attainment and Salem numbers

A fixed unit achieving $`q(\alpha)=q_*`$ and having no conjugate of modulus one satisfies $`s_n(\alpha)\le C_\alpha q_*^n`$ for every $`n`$. To see this, cut a word after $`a`$ digits and consider two pairs giving the same sum. Their carry $`z=\alpha^{-a}(u-u')=v'-v`$ belongs to $`\mathbb Z[\alpha]`$ since $`\alpha`$ is a unit. At an expanding conjugate the first expression bounds $`|z|`$ by a convergent geometric sum independent of $`a`$. At a contracting conjugate the second expression gives such a bound independent of the length of the second block. The bounded embedding box contains at most $`C_\alpha`$ lattice points. Relative to a fixed pair in any fiber the carry determines both other coordinates. Consequently $`s_{a+b}\ge s_as_b/C_\alpha`$ and iteration gives the asserted upper bound. Such a minimizer would contribute roots at every sufficiently large splitting prime at factor $`C_\alpha`$, after excluding the density-zero set of primes with low orders.

For Salem numbers let $`\sigma_*`$ be their infimum. Then the following limit holds without assuming that this infimum exceeds one:

```math
 \min_{\lambda\ \mathrm{Salem}}\frac{s_n(\lambda)}{\sigma_*^n}
             \longrightarrow\infty .                                 \tag{5}
```

For $`1<\lambda<2`$ its real expansions cover an interval under the two inverse digit maps, giving $`s_n(\lambda)\ge\lambda^n`$. Its embedding lattice gives the matching exponential upper rate; hence $`q(\lambda)=\lambda`$. For $`\lambda\ge2`$ all binary sums are distinct. Since $`\sigma_*\le1.176281<3/2`$, (3) and the finite-list argument apply within the Salem family with $`q_*`$ replaced by $`\sigma_*`$. Failure of (5) would force a single fixed Salem number equal to $`\sigma_*`$ on an infinite sequence of widths with bounded ratio. This is impossible when $`\sigma_*=1`$; otherwise the fixed-source count below the plastic number gives $`s_n(\sigma_*)\gg_{\sigma_*}\sigma_*^n n^{d-2}`$, where a Salem degree $`d`$ is at least four. [Fixed Salem support and its polynomial factor](how-many-binary-subset-sums-does-a-small-salem-number-have.md)
