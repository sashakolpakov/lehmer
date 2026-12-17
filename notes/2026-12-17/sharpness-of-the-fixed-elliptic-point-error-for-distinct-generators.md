# Sharpness of the theta-series estimates for distinct generators

For $`n=\lceil\log_2p\rceil`$ and $`n`$ generators of the additive group $`\mathbb F_p`$, write $`Y`$ for the number of their ordinary subset sums and $`g=(\ln Y)/n`$. At the point $`i`$ let each digit $`v`$ independently have weight proportional to $`e^{-2\pi v^2}`$ on odd integers. For an odd prime $`\ell`$ restrict the digits further to $`v\equiv\pm1\bmod 2\ell`$. The notation $`\ell=1`$ means all odd digits. If $`R_s`$ is the resulting probability of residue $`s`$, set

~~~math
 b_\ell=\frac1n\ln\left(2\sum_s\frac{4^n R_s}{1+4^n R_s}\right).
~~~

An endpoint with probability at least $`4^{-n}`$ contributes at least one to the quantity inside the logarithm. The bounds for arbitrary lists give $`b_1\le (1/(2\ln2)+o(1))g\ln(1/g)`$ when $`g\to0`$, and $`b_\ell-g\ll \ln(2\ell)/\ell^2+1/n`$ for prime filters. Both orders can occur with all generators distinct up to sign, at the natural prime width. [Unfiltered bound](ordinary-subset-counts-at-one-fixed-elliptic-point.md) · [Filtered bound](how-accurately-a-fixed-elliptic-point-measures-the-original-cyclic-growth-rate.md)

## The unfiltered leading constant

Let $`n`$ grow and choose any prime $`2^{n-1}<p\le2^n`$. Put $`k=\lfloor\sqrt n\rfloor`$, $`L=\lfloor\sqrt{n/k}/20\rfloor`$, $`Q=4L+4`$ and $`A=4n^2`$. Take the generators

~~~math
 1,\ldots,n-k,\qquad A,AQ,\ldots,AQ^{k-1}.
~~~

The subset sums on the initial interval fill every integer through $`W=(n-k)(n-k+1)/2`$. Distinct choices on the last $`k`$ sites yield distinct multiples of $`A>W`$ by uniqueness of base-$`Q`$ digits. Also $`AQ^k=\exp(o(n))<p/4`$ for all sufficiently large $`n`$. There is no modular wraparound, and $`Y=(W+1)2^k`$. Thus $`g\sim(\ln2) k/n`$.

Hold the first $`n-k`$ digits at $`+1`$. At each of the last $`k`$ sites allow all positive odd integers at most $`L`$. The selected endpoints are distinct by the same base expansion and magnitude bounds. The ratio of any of their word probabilities to that of a single sign word is at least $`e^{-2\pi kL^2}`$. A sign word has probability $`(2f)^{-n}`$ with $`f=\sum_{j\ge0}e^{-8\pi j(j+1)}<1.01`$. Since $`kL^2\le n/400`$, every selected probability exceeds $`4^{-n}`$. Consequently

~~~math
 b_1\ge\frac{k}{n}\ln\lceil L/2\rceil
      \ge\frac{k}{n}\left(\frac12\ln(n/k)-O(1)\right).
~~~

Together with the all-list upper bound this yields $`b_1/(g\ln(1/g))\to1/(2\ln2)`$.

## The cost of a prime filter

Fix a sufficiently large odd prime $`\ell`$, let $`n`$ tend to infinity, and use the same list with

~~~math
 k=\left\lfloor\frac{n}{8\ln(8\ell)}\right\rfloor,\qquad
 h=\left\lfloor\frac{n}{200\ell^2}\right\rfloor,\qquad Q=16\ell+8 .
~~~

Again $`AQ^k<p/4`$ for all sufficiently large $`n`$, since $`\ln Q/(8\ln(8\ell))<\ln2`$. There are $`(W+1)2^k`$ binary endpoints. Fix $`+1`$ on the first block. On the last block choose exactly $`h`$ sites for digits $`\pm(2\ell-1)`$ and use digits $`\pm1`$ elsewhere. All these digits survive the filter. Their signed base expansions are distinct because the largest place of disagreement dominates the sum from all smaller places, and there is no modular wraparound. The number of selected endpoints is $`2^k\binom kh`$.

Conditioning on the filter increases the probability of every surviving word. Its unfiltered probability is at least $`(2f)^{-n}\exp(-8\pi h\ell^2)>4^{-n}`$ since $`h\ell^2\le n/200`$. The selected values give

~~~math
 b_\ell-g\ge\frac{\ln\binom kh-\ln(W+1)}{n}.
~~~

The inequality $`\binom kh\ge(k/h)^h`$ and $`W=O(n^2)`$ give $`\liminf_{n\to\infty}(b_\ell-g)\ge c\ln\ell/\ell^2`$ for an absolute $`c>0`$. These constructions use lists with an interval and a spaced block. A sharper estimate for consecutive powers may exploit the algebraic relations among those powers.
