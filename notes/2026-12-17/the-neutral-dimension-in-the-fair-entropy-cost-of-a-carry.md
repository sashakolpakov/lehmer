# The neutral dimension in the fair entropy cost of a carry

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$, let $`H=\ln M(\alpha)>0`$, and let $`s`$ be the number of conjugates on the unit circle, counting both members of a complex pair. Write $`H_m`$ for the Shannon entropy in nats of the sum of independent fair choices of $`1,\alpha,\ldots,\alpha^{m-1}`$. Its entropy rate $`a=\inf_m H_m/m`$ is the limit of $`H_m/m`$ by subadditivity. Put

~~~math
 P_\alpha=\prod_{|z|\ne1}\frac1{\big||z|-1\big|},\qquad
 C_\alpha=d\ln3+[\ln P_\alpha]_++\tfrac83 s\ln2,
 \qquad [u]_+=\max(0,u),
~~~

where the product ranges over the conjugates with multiplicity. For every $`m\ge1`$ and every integer $`g\ge0`$,

~~~math
 H_m\le(m+g)a+\left[\frac{s}{2}\ln m-gH\right]_++C_\alpha.           \tag{1}
~~~

Choosing $`g=\lceil(s/(2H))\ln m\rceil`$ gives

~~~math
 0\le H_m-ma\le\frac{sa}{2H}\ln m+C_\alpha+a .                        \tag{2}
~~~

For $`s=0`$, taking $`g=0`$ removes the last $`a`$. Thus finite-width entropy bounds the rate from below with an explicit error. The constants can increase with the degree or as conjugates approach the unit circle. The earlier worst-case carry estimate counts all decompositions of a word and gives a factor of order $`m^s`$ per cut. Here the fair endpoint law costs only half the neutral logarithm, and leaving $`g`$ sites empty reduces the cost by $`gH`$. [Worst-case carries on the ordinary blocks](../2026-12-12/how-two-block-carries-bound-the-upper-edge-of-the-ordinary-graph.md#the-size-of-the-carry-set-at-a-fixed-source) · [Earlier Garsia entropy convergence estimates of Akiyama, Feng, Kempton and Persson](https://arxiv.org/abs/1801.07118)

## Peeling the last block

Let $`b=m+g`$. Suppose $`j`$ length-$`m`$ blocks occur below the current block, with initial exponents $`0,b,\ldots,(j-1)b`$. Write $`A`$ for the sum already transmitted and $`B`$ for the ordinary endpoint in the current block. Given $`W=A+\alpha^{jb}B`$, bound the conditional entropy of $`B`$. If $`(A',B')`$ is another decomposition, the carry $`D=B-B'`$ is an algebraic integer in $`\mathbb Z[\alpha]`$. In an embedding sending $`\alpha`$ to $`z`$ with $`|z|>1`$, compute $`D=\alpha^{-jb}(A'-A)`$. Its magnitude is at most $`|z|^{-g}/(|z|-1)`$ because the prefix stops before the guard. At $`|z|<1`$ the difference in the last block has magnitude at most $`1/(1-|z|)`$. Both bounds are independent of the length of the prefix.

At each neutral embedding define a shell index $`J_z`$ as the least nonnegative integer $`l`$ with $`|B(z)-\mathbb EB(z)|\le2^l\sqrt m`$. Here the embedding is applied to the endpoint before computing the expectation. Its centered second moment is $`m/4`$ by independence. Consequently $`\Pr(J_z>l)\le4^{-l-1}`$ for every $`l\ge0`$, and $`\mathbb EJ_z\le1/3`$. Comparison to the geometric probabilities $`2^{-l-1}`$ gives entropy at most $`(1+\mathbb EJ_z)\ln2`$. The full vector of shell indices has entropy at most $`(4/3)s\ln2`$. Conjugate indices may be repeated without affecting this upper bound.

Given $`W`$ and the shell indices, each neutral diameter of the possible $`B`$ is at most $`2^{J_z+1}\sqrt m`$. Form the product of all the embedding diameter bounds,

~~~math
 V=P_\alpha e^{-gH}m^{s/2}\,2^{s+\sum_{|z|=1}J_z}.
~~~

For a finite family of order elements with these diameters, the number of elements is at most $`3^d\max(1,V)`$. To prove this, scale each embedding coordinate by its diameter bound. Conjugate pairs use equal scales. The scaled points have mutual distance at least $`V^{-1/d}`$ in the maximum of the real absolute values and complex moduli, since every nonzero difference has absolute integer norm at least one. Balls of radius $`V^{-1/d}/2`$ about the scaled points have disjoint interiors, and all lie in a ball of radius $`1+V^{-1/d}/2`$ about any one of the points. Comparing volumes in real dimension $`d`$ proves the estimate. When $`V<1`$ even two points are impossible.

The conditional entropy of the last block is therefore at most the entropy of its shell indices plus $`d\ln3+\mathbb E\max(0,\ln V)`$. Taking positive parts termwise for the constant, shell and variable factors and using the preceding moment bound gives

~~~math
 H(B\mid W)\le \left[\frac{s}{2}\ln m-gH\right]_++C_\alpha .
~~~

Since $`A,B`$ are independent and $`A`$ is determined by $`W,B`$, adjoining one block increases the entropy of $`W`$ by $`H_m-H(B\mid W)`$. After $`k`$ blocks we can fill the empty sites with independent fair bits, which increases entropy or leaves it equal. The resulting length is $`kb-g`$. Divide the resulting inequality for $`H_{kb-g}`$ by $`k`$ and let $`k\to\infty`$, holding $`m,g`$ fixed. This proves (1).

## Uniformity for moving algebraic units

The radial factors in $`C_\alpha`$ have a joint bound in terms of the degree and Mahler measure. Suppose first the monic irreducible minimal polynomial $`P`$ is reciprocal. Put $`q=(d-s)/2`$, the number of expanding conjugates, and write $`\Delta`$ for its discriminant. Then

~~~math
 P_\alpha\le \frac{4^q d^{\,d+2q}M(\alpha)^{2d-1}}{|\Delta|}.          \tag{4}
~~~

For every expanding conjugate $`z`$ of modulus $`r>1`$, the contracting conjugate $`w=1/\bar z`$ is its partner. The $`q`$ pairs are disjoint. In the Vandermonde matrix of the roots subtract the row at $`w`$ from the row at $`z`$ and divide by $`z-w`$. In column $`j`$ (starting at zero) the divided difference has magnitude at most $`j r^{j-1}`$ for $`j\ge1`$. Thus its row norm is at most $`d^{3/2}r^{d-1}`$, while each unmodified row at a root $`v`$ has norm at most $`\sqrt d\max(1,|v|)^{d-1}`$. Hadamard's bound gives

~~~math
 \prod_{|z|>1}|z-1/\bar z|^{-2}
       \le \frac{d^{\,d+2q}M(\alpha)^{2d-2}}{|\Delta|}.
~~~

The paired radial factor in $`P_\alpha`$ equals $`|z-w|^{-2}(r+1)^2/r`$. Its numerator factor $`(r+1)^2/r`$ is at most $`4r`$. Multiplication proves (4).

If $`P`$ is nonreciprocal, form the product with its monic reciprocal. This product is squarefree, has degree $`2d`$, and has measure $`M(\alpha)^2`$. The preceding Vandermonde proof only requires a squarefree monic reciprocal polynomial. The radial factor for the product is $`P_\alpha^2`$, since for each original root of modulus $`r`$ the pair of factors contributes $`r/|1-r|^2`$ and the root moduli multiply to one. There are no unit-circle roots in this case, since any such root of the real polynomial would be shared with its reciprocal. The discriminants in both cases have absolute value at least one. It follows that $`C_\alpha=O(d\ln(2d)+dH)`$ with an absolute constant for all nontorsion algebraic units.

In particular for units varying with $`m`$, with bounded log measures and degrees $`d=o(m/\ln m)`$, the difference $`H_m/m-a`$ tends uniformly to zero under that degree bound. Indeed $`a\le H`$ by the algebraic endpoint upper bound, $`s\le d`$, and the error terms in (2), divided by $`m`$, tend to zero. The discriminant factor in (4) remains available at larger degrees.

## What polynomial guessing bounds exclude

Let $`n=\lceil\log_2p\rceil`$ and fix $`k\ge2`$. Transmit $`k`$ independent length-$`n`$ blocks of fair bits in $`\mathbb F_p`$ at stride $`b=n+g`$. Let $`s_{k,b}(p,x)`$ be the best probability of recovering their ordered endpoints from the single residue. Take $`g=\lfloor c\ln n\rfloor`$ with fixed $`c\ge0`$. If the fixed unit $`\alpha`$ satisfies $`ka<\ln2`$, then on a set of split primes of positive relative density its eligible reductions obey

~~~math
 s_{k,b}(p,x)\gg_{\alpha,k,c}
      n^{-(k-1)[s/2-cH]_+}.                                             \tag{3}
~~~

In particular at exactly contiguous blocks a uniform upper bound $`s_{k,n}=o(n^{-S(k-1)/2})`$ on a density-one set of primes forces $`a\ge(\ln2)/k`$ for **every** nontorsion unit with $`s\le S`$. This includes every neutral-free unit with just the upper bound $`o(1)`$. Since algebraic endpoints have entropy rate at most $`\ln M(\alpha)`$ it would give $`M(\alpha)\ge2^{1/k}`$ throughout that signature range. A polynomial bound with exponent $`A>0`$ at guard $`g=\lfloor c\ln n\rfloor`$ likewise excludes every candidate with $`(k-1)[s/2-cH]_+<A`$ from the low-entropy branch. These implications use a fixed exponent independent of the varying degree within the tested family. [Algebraic endpoint upper bound, Lemma 5](https://arxiv.org/pdf/1810.13363#page=4)

For (3), choose one fixed $`T\ge1`$ large enough in terms of $`k,s`$ that, with probability at least $`3/4`$, all neutral coordinates in all $`k`$ blocks differ from their means by at most $`T\sqrt n`$. The second-moment bound and the union bound suffice. Given the full algebraic sum, peel possible last-block endpoints subject to those bounds. Their number at every stage is at most

~~~math
 3^d\max\left(1,P_\alpha (2T)^s n^{s/2}e^{-gH}\right)
 \ll_{\alpha,k,c} n^{[s/2-cH]_+}.
~~~

After $`k-1`$ cuts the first block is determined. This constructs a list with the required polynomial size, independently of the observed algebraic sum.

On primes splitting completely in the normal closure, assume also that the reduction of $`\alpha`$ has order at least $`n`$, which removes a set of relative density zero by the short-power norm bound. The algebraic full sum has entropy at most $`kH_n=(ka+o(1))n`$. It can be recovered with probability $`1-o(1)`$ from its single reduction on all but a density-zero set of these primes. For clarity, the fixed-source sieve bounds the probability that two distinct algebraic sums reduce to the same element by $`p^{-1}(\ln p)^{O(1)}`$. This follows by averaging the prime divisors of their nonzero norms, whose logarithms are $`O_{\alpha,k}(n+g+\ln n)`$ on each dyad. The information of the algebraic full sum has variance at most twice its entropy as a sum of independent fair binary choices. Its entropy is below $`(1-\epsilon)\ln p`$ for fixed $`\epsilon>0`$, so restrict decoding to sums of probability at least $`p^{-1+\epsilon/2}`$. Chebyshev bounds the probability lost by $`o(1)`$. Multiplying the collision estimate by $`p^{1-\epsilon/2}`$ bounds the probability of an additional such candidate by $`o(1)`$. [Fixed-source prime sieve](the-decoding-threshold-for-separated-ordinary-subset-sums.md#almost-consecutive-blocks-suffice-for-the-conjecture) · [Information variance bound](varentropy-and-support-size-for-sums-of-independent-binary-choices.md)

Reduce the list attached to the recovered sum. Its success probability is at least $`3/4-o(1)`$, and choosing a single entry uniformly gives (3). More generally, if $`g=o(n)`$ and $`gH-(s/2)\ln n\to+\infty`$, one can take $`T\to\infty`$ slowly enough that the product of diameters is below one. Every cut then has at most one admissible last block, and the success probability at these same reductions tends to one. An unconditional uniform estimate on guessing probability at the remaining eligible reductions is still needed.

## A single prime and a moving source

Suppose $`P(x)=0\bmod p`$ for the minimal polynomial of a nontorsion unit $`\alpha`$. At stride exactly $`n`$ the preceding estimates give the following alternative at every prime.

~~~math
 \ln p\le d\ln(kn)+(kn-1)H
 \qquad\text{or}\qquad
 s_{k,n}(p,x)\ge
 \exp\!\left(-(k-1)\{(s/2)\ln n+C_\alpha\}\right).                      \tag{5}
~~~

Indeed a nonzero difference of two algebraic $`kn`$-word endpoints has log absolute norm at most $`d\ln(kn)+(kn-1)H`$ by bounding its signed coefficients at the conjugates. When the first inequality fails, reduction is injective on all full endpoints, hence also on the shorter blocks. Thus the native and reduced guessing probabilities agree. The peeling entropy bound at $`g=0`$ gives conditional tuple entropy at most $`(k-1)((s/2)\ln n+C_\alpha)`$. At each observed endpoint the largest posterior probability is at least the exponential of minus the posterior entropy. Average this inequality and apply Jensen to prove the second alternative.

For fixed $`k`$ and bounded $`H`$, suppose the moving sources have $`s=o(\ln n)`$ and $`d\ln(2d)=o((\ln n)^2)`$. If the unbroken-word test $`s_{k,n}\le1/\lceil\exp((\ln(2n))^2)\rceil`$ holds, the second branch of (5) is impossible eventually by the uniform bound on $`C_\alpha`$. Thus at these individual primes $`H\ge(\ln p-d\ln(kn))/(kn-1)`$, whose right side tends to $`(\ln2)/k`$. Equivalently, sources in that signature and degree range below the log-measure threshold by any fixed $`\delta>0`$ violate the guessing bound at every sufficiently large reducing prime in the sequence.
