# Guessing consecutive blocks when a signed collision crosses the boundary

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`n`$. Choose fair independent bits on the first $`kn`$ powers for $`k\ge2`$. Write $`s_{k,n}`$ for the best probability of guessing all $`k`$ individual length-$`n`$ block sums from their total. Let $`Y_b`$ count distinct subset sums of the first $`b`$ powers. The target is $`s_{k,n}\le1/\ell_n`$ where $`\ell_n=\lceil\exp((\ln(2n))^2)\rceil`$. [Unbroken-word criterion](the-decoding-threshold-for-separated-ordinary-subset-sums.md#one-guess-from-an-unbroken-ordinary-word)

Take sites $`S=\{0=e_1\lt e_2\lt \cdots\lt e_w\}`$ with $`e_w\le n`$ and coefficients $`u_j\in\{-1,1\}`$ satisfying $`\sum_{j=1}^w u_j x^{e_j}=0`$. Choose an internal gap $`g=e_{j+1}-e_j`$ with nonzero partial sum $`c=\sum_{a\le j}u_ax^{e_a}`$. Let $`D_g`$ be the largest size of a dissociated subset of $`1,x,\ldots,x^{g-1}`$, meaning that all of its binary subset sums are distinct. Put $`\Delta=|S-S|`$ using integer differences of sites.

**Finite bound.** At every prime,

~~~math
                   s_{k,n}\le(1-2^{-w})^{\lceil D_g/\Delta\rceil}.
                   \tag{1}
~~~

In particular, the single signed relation ensures the one-guess inequality whenever $`2^{-w}D_g/\Delta\ge\ln\ell_n`$. The estimate applies even for two blocks. It bounds the probability of guessing the block sums with their actual multiplicities.

There is also a version counting many allowed switches on the same sites. Split $`S`$ at the same gap. Suppose $`m`$ disjoint pairs of binary assignments on $`S`$ have equal total readings within each pair. Orient each pair so that the difference of its left readings is the same fixed $`c\ne0`$. Then $`1-2^{-w}`$ in (1) can be replaced by $`1-m2^{-w}`$. The two assignments in a pair may use many bits on either side.

## Independent orientations at one boundary

Place copies of $`S`$ at offsets $`b=n-e_{j+1},\ldots,n-e_j-1`$. All $`g`$ offsets are nonnegative and the last used site is at most $`2n-1`$. The first $`j`$ sites of a copy are strictly before the cut at $`n`$ and the rest are on the other side. Its two sign assignments, given by the positive and the negative coefficients, have equal total and left-reading difference $`cx^b`$. Since these offsets are consecutive there is a set of $`D_g`$ of them on which $`cx^b`$ is dissociated. Two copies meet only if their offsets differ by an element of $`(S-S)\setminus\{0\}`$. Greedy selection therefore leaves at least $`t=\lceil D_g/\Delta\rceil`$ disjoint copies.

In the version with $`m`$ pairs, each chosen copy lands in a paired assignment with probability $`2m/2^w`$, independently across copies. Give the decoder all bits outside these copies, the complete assignment on unpaired copies, and the unordered pair label on each paired copy. This can only increase success. Conditional on this information the total is fixed and the remaining orientations are independent fair bits. Distinct orientations give distinct first-block sums by dissociation, so the best conditional success with $`a`$ paired copies is $`2^{-a}`$. Averaging the binomial count gives $`(1-m2^{-w})^t`$. Taking the two sign assignments as a single pair proves (1).

For an individual multiplier this argument also gives $`Y_n\ge(1-m2^{-w})^{-t}`$. Indeed $`s_{2,n}\ge\max_z\Pr(X=z)\ge1/Y_n`$, where $`X`$ is the ordinary first-block endpoint. Guess the most likely second endpoint and use the total to obtain the first. For the uniform exponential support problem, (1) gives a sufficient regime for the fixed-block test on the marks in question. A hypothesis covering every eligible mark on a density-one set for some $`k`$ would be needed to invoke the global consequence $`Y_n\ge p^{1/k}`$.

## Gaps and spans of all sparse relations at a violation

Set

~~~math
 f(v)=\left(\frac{\ln(e^e+v)}{\ln\ln(e^e+v)}\right)^3,\qquad
 B=2^w w^2(\ln(2n))^2 .
~~~

The all-prime dissociation estimate gives $`D_g\gg g/f(g)`$ for all $`g\le n`$ at sufficiently large primes, with an absolute constant. Thus if $`s_{k,n}>1/\ell_n`$, every internal gap with nonzero partial sum satisfies

~~~math
                   g\ll B f(B).                                      \tag{2}
~~~

Indeed (1) gives $`g/f(g)\ll2^w\Delta\ln\ell_n\ll B`$ since $`\Delta\le w(w-1)+1`$. First use $`f(g)=O(\sqrt g)`$ to obtain $`g=O(B^2)`$, and then $`f(g)=O(f(B))`$. These constants are independent of $`k,w`$ and the prime. [All-prime dissociation rank up to logarithmic width](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

For an inclusion-minimal signed collision, every partial sum is nonzero. Here minimal means that no nonempty proper subset of these signed terms sums to zero. Every such collision at a violation has span $`O(w B f(B))`$. In particular, given $`a>0`$ and $`0\lt \eta\lt a`$, any minimal collision of span at least $`n^a`$ and weight $`w\le(a-\eta)\log_2 n`$ proves the target at that multiplier for every sufficiently large prime. The same conclusion holds for a single gap at least $`n^a`$ carrying a nonzero partial sum.

This leaves an explicit small collection at each prime for the violations that do have a short signed relation. For $`2\le W\le C\ln n`$ at most

~~~math
                   \exp\big(O_C(W^2+W\ln\ln(3n))\big)
~~~

distinct nonzero eligible multipliers can both violate the one-guess inequality and have any signed collision of weight at most $`W`$ and span at most $`n`$. Choose a minimal signed subrelation and normalize its first site to zero. Its span is at most $`L=\lceil C_1W B_W f(B_W)\rceil`$, with $`B_W=2^W W^2(\ln(2n))^2`$ and a sufficiently large absolute $`C_1`$ by (2). There are at most $`W[2(L+1)]^W`$ possible nonzero signed polynomials. Each has at most $`L`$ roots modulo $`p`$ and $`\ln(L+1)=O_C(W+\ln\ln(3n))`$. This proves the count without constructing a catalogue of algebraic numbers. At fixed $`W`$ it is polynomial in $`\ln n`$. Every remaining violation has no signed relation of weight at most $`W`$ in the tested span.

The common-spacing result for ratios of narrow windows uses simultaneous lags and bounds the original support under different spacing hypotheses. Here one gap with a nonzero partial sum controls the decoder on unbroken words directly, including at growing collision weights. A bound on this decoder for all eligible multipliers remains open. [Common-spacing hypotheses](the-common-spacing-of-collisions-between-short-signed-sums.md)
