# The sharp support cost of a small cusp ball for any list

Let $`A=(a_1,\ldots,a_n)`$ be a list in $`\mathbb F_p`$ with at least one nonzero entry. Let $`Y`$ count its distinct binary subset sums, $`g=(\log Y)/n`$, and let $`b`$ denote its maximum number of sites with distinct binary subset sums on all subsets. At a frequency $`t`$ put

~~~math
 D(t)=\sum_{j=1}^n\|t a_j/p\|^2,\qquad
 F(u)=\frac1p\#\{t:D(t)\le nu\},
~~~

where the distance is to the nearest integer. These are the normalized cusp orders at level $`2p`$. Fix $`s>1`$. Uniformly in the lists and primes, as $`g\to0`$,

~~~math
 -\frac{\log F(g^s)}{n}
 \le O_s(g)+\frac bn\left(\frac{s-1}{2}\log(1/g)
                   +\log\log(1/g)+O_s(1)\right).
~~~

In particular the leading upper coefficient of $`g\log(1/g)`$ is $`(s-1)/(2\log 2)`$, since $`2^b\le Y`$. This coefficient is optimal, even among distinct lists with no opposite pair and $`n=\lceil\log_2p\rceil`$. Thus the bound applies to the power progression at its original width without any hypothesis on a lifting polynomial or its degree. At $`s=2`$ the worst-case coefficient is $`1/(2\log2)`$. [Cusp readings and the two-sided Gaussian comparison](a-siegel-unit-counting-ordinary-binary-sums-in-one-prime-cycle.md)

## Amplifying the ordinary binary walk

For any integer $`q\ge1`$, sum $`q`$ independent fair words, with the same list $`A`$ each time. At each site its digit has law $`\mathrm{Bin}(q,1/2)`$ independently. For an integer $`B\ge1`$ each digit belongs to the centered interval $`[q/2-B,q/2+B]`$ with probability at least $`r=1-2e^{-2B^2/q}`$, by the binomial Chernoff bound. Suppose $`r>0`$. On the event that all digits belong to this interval, the resulting sums occupy at most $`Y(2B)^b`$ elements. Indeed these intervals have at most $`2B+1`$ integer digits, and translating digit intervals preserves cardinality. [Support bound for a wider digit box from the binary representatives](../../research/lehmer-mahler-measure/how-binary-dissociation-controls-the-size-of-every-wider-digit-box.md#counting-the-binary-faces-of-a-representative-family)

By Cauchy–Schwarz on these elements, the collision probability of two independent copies of the amplified walk is at least $`r^{2n}/(Y(2B)^b)`$. By Fourier inversion it is precisely the mean over $`t`$ of $`\prod_j|\cos(\pi t a_j/p)|^{2q}`$. This integrand is at most one everywhere, and at most $`e^{-\pi^2qnu}`$ off the cusp ball by $`\cos^2(\pi y)\le e^{-\pi^2\|y\|^2}`$. We obtain the finite estimate

~~~math
           F(u)\ge \frac{r^{2n}}{Y(2B)^b}-e^{-\pi^2qnu}.
~~~


Write $`L=\log(1/g)`$ and take $`q=\lceil 10(s+1)g^{1-s}L\rceil`$, $`B=\lceil\sqrt{q\log(2/g)}\rceil`$. For sufficiently small $`g`$ at fixed $`s`$, one has $`r\ge1-g`$ and $`\log(2B)\le ((s-1)/2)L+\log L+O_s(1)`$. The negative logarithm of the first term is at most $`ng(5+\log(2B)/\log2)`$, using $`b\le ng/\log2`$. At $`u=g^s`$ the negative logarithm of the second term is at least $`10\pi^2(s+1)ngL`$. The difference exceeds $`\log 2`$ uniformly for sufficiently small $`g`$, including when $`ng`$ stays bounded, since $`ng\ge\log 2`$. Keeping half the first term proves the stated estimate.

## Distinct prime-field lists attaining the coefficient

Fix sufficiently small $`\delta>0`$. At any increasing sequence of odd primes put $`n=\lceil\log_2p\rceil`$, $`k=\lfloor\delta n\rfloor`$. Use the consecutive integers $`1,\ldots,n-k`$ and $`k`$ further entries independently uniform in $`\mathbb F_p`$. With probability tending to one as $`p\to\infty`$ these further entries are dissociated: the probability of any nontrivial signed relation on them is at most $`3^k/p`$. All entries are nonzero and distinct up to sign with probability tending to one, by a union bound of order $`n^2/p`$. On this joint event

~~~math
 2^k\le Y\le 2^k\left(1+\frac{(n-k)(n-k+1)}2\right),
 \qquad g=\delta\log2+o(1).
~~~

The deterministic upper bound gives $`g\le 2\delta`$ for all sufficiently large $`n`$ at fixed $`\delta`$.

At each $`t\ne0`$ the $`k`$ extra phases are independent and uniform on the prime grid. For a uniform grid point $`U/p`$ and any $`v>0`$, monotone integral comparison gives $`\mathbb E e^{-v\|U/p\|^2}\le p^{-1}+\sqrt{\pi/v}`$. Use $`v=\delta^{1-s}`$ and discard the phases from the consecutive integers to get

~~~math
 \mathbb E F((2\delta)^s)
 \le p^{-1}+\exp(2^s n\delta)
       \left(p^{-1}+\sqrt{\pi}\,\delta^{(s-1)/2}\right)^k .
~~~

With probability at least $`2/3`$ the measured fraction is at most three times this bound. Intersect with the preceding events of probability tending to one and use monotonicity $`F(g^s)\le F((2\delta)^s)`$. For each fixed sufficiently small $`\delta`$ and all sufficiently large $`p`$, this gives lists satisfying

~~~math
 -\frac{\log F(g^s)}{n}\ge \frac{s-1}{2}\delta\log(1/\delta)-O_s(\delta).
~~~

Here the $`1/p`$ contribution is negligible since $`\delta\log(1/\delta)\to0`$ whereas $`\log p/n\to\log2`$. First let the prime grow at fixed $`\delta`$ and then take $`\delta\downarrow0`$. Along a diagonal sequence $`g\to0`$ and the ratio $`-\log F(g^s)/(n g\log(1/g))`$ tends to $`(s-1)/(2\log2)`$. The construction uses general distinct directions. An improvement at this scale for all geometric lists would need a property of those directions beyond distinctness and support size.
