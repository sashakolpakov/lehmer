# The density of the parity series after a first score drop

Let $`G_u`$ be the least $`2^{\deg P}L(P^{[u]})`$ over monic irreducible nontorsion integer unit polynomials. The transform raises each root to its $`u`$th power, and $`L`$ sums the absolute coefficients. Define $`c_m=(G_{64m^6}/1024)\bmod 2`$, with values in $`\{0,1\}`$. The divided logarithmic derivative of the score Euler product supplies the series $`F=\sum_{n\ge1}f_n q^n`$ over $`\mathbb F_2`$ with

~~~math
 f_n=0\quad(2\mid n),\qquad f_n=\sum_{d\mid n}c_d\pmod 2\quad(2\nmid n).
~~~

Suppose some nontorsion unit has Mahler measure below that of the degree-ten Lehmer polynomial. This is the first-drop alternative at large dyadic widths. Let $`M`$ be the least $`m`$ coprime to $`31`$ with $`c_m=0`$. Put $`b=(17/6)^{1/6}`$. We use three consequences of the score comparison. All multiples of $`31`$ have bit zero, all $`m<M`$ prime to $`31`$ have bit one, and $`c_m=0`$ for every $`m\ge bM`$. The bits between $`M`$ and $`bM`$ may be arbitrary for the theorem below. [Score comparison and cutoff](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md) · [The divided logarithmic derivative](a-weight-twelve-cusp-form-test-at-primes-and-their-squares.md)

The natural density $`D`$ of the indices with $`f_n=1`$ exists and satisfies, uniformly for sufficiently large $`M`$,

~~~math
 D\asymp\frac{1}{(\log M)^\delta(\log\log M)^{3/2}},
 \qquad \delta=1-\frac{1+\log\log 2}{\log 2}.
~~~

The implied constants are absolute. This is the same order as the density of the integers possessing a divisor between $`M`$ and $`2M`$. Existence follows from periodicity, since only finitely many $`c_d`$ are nonzero. The positive lower and upper estimates use the actual cutoff. Without a drop the known series is the sum modulo two of the discriminants at levels one and $`31`$, so its support lies on two square sequences of density zero. [Ford, Theorem 1 and Corollary 2](https://arxiv.org/pdf/math/0401223#page=5) · [Discriminant identity](a-weight-twelve-cusp-form-test-at-primes-and-their-squares.md)

## Upper bound from the first prime of odd valuation

For natural-density calculations the prime valuations $`v_p(n)`$ at any finite list of primes are independent and have tails $`\Pr(v_p(n)\ge j)=p^{-j}`$ by the Chinese remainder theorem. All divisor events in a fixed bounded interval use just finitely many primes. Conditioning a valuation to be even gives the tails $`p^{-2\lceil j/2\rceil}\le p^{-j}`$. Such conditioning can only decrease the probability of an increasing event on the valuations. This follows by coupling each valuation with its unconditional version by the same uniform random quantile.

Restrict to odd $`n`$ and let $`\ell`$ be the first odd prime other than $`31`$ at which $`v_\ell(n)`$ is odd. For $`L=\exp(\sqrt{\log M})`$, the density with no such prime up to $`L`$ is at most

~~~math
 \prod_{2\lt p\le L,\ p\ne31}\frac{p}{p+1}\ll\frac1{\log L},
~~~

by Mertens' product theorem, since $`\Pr(v_p(n)\text{ is even})=p/(p+1)`$. Also the density with $`\ell\le L`$ and $`\ell^{v_\ell(n)}>\sqrt M`$ is at most $`L/\sqrt M`$. For each fixed prime this event requires divisibility by its least power exceeding $`\sqrt M`$. Both discarded densities are smaller than the asserted order. [Mertens' product theorem](https://wiki.math.ntnu.no/_media/ma3150/2019v/chebyshev_mertens.pdf#page=2)

Fix a remaining $`\ell`$ and its odd valuation $`2a+1`$. Write $`n=\ell^{2a+1}m`$ with $`\ell\nmid m`$. Pair the divisors with $`\ell`$-exponents $`2i`$ and $`2i+1`$, for $`0\le i\le a`$. If $`f_n=1`$, at least one pair with smaller divisor $`e=\ell^{2i}t`$, $`t\mid m`$, has unequal bits. Both bits would be zero if $`31\mid e`$. Otherwise they agree below $`M`$ when $`\ell e<M`$, and vanish when $`e\ge bM`$. Thus $`M/\ell\le e<bM`$, forcing a divisor $`t`$ of $`m`$ in one of the intervals

~~~math
 \frac{M}{\ell^{2i+1}}\le t<\frac{bM}{\ell^{2i}}.
~~~

Given the label and its valuation, the smaller eligible primes have even valuation, the $`2`$- and $`\ell`$-valuations of $`m`$ are zero, and the remaining valuations are unrestricted. Thus the probability of a divisor in each interval is bounded by its unrestricted natural density. Enlarge that interval to $`(y,z]`$ with $`y=M/(2\ell^{2i+1})`$, $`z=bM/\ell^{2i}`$. We have $`y\ge\sqrt M/2`$, $`z/y=2b\ell`$ and $`\log\ell\le\sqrt{\log M}`$. For large $`M`$ these give $`2y\le z\le y^2`$. Ford's Theorem 1(v), with $`u=\log(z/y)/\log y`$, bounds this density by a constant times

~~~math
 \frac{u^\delta}{(\log(2/u))^{3/2}}
 \ll\frac{(\log(2\ell))^\delta}{(\log M)^\delta(\log\log M)^{3/2}} .
~~~

The bound applies by taking the integer counting range to infinity at fixed $`y,z`$. [Ford, Theorem 1(v)](https://arxiv.org/pdf/math/0401223#page=5)

The density of each label $`\ell`$ is $`O(1/(\ell\log\ell))`$ by the same product estimate. Conditional on odd valuation at $`\ell`$, the mean of $`a+1`$ is $`1/(1-\ell^{-2})`$, since the probabilities of successive values of $`a`$ have ratio $`\ell^{-2}`$. Summing the interval bounds and the discarded densities proves the upper estimate. Indeed $`\sum_{\ell\ {\rm prime}}(\log(2\ell))^\delta/(\ell\log\ell)`$ converges by the prime number theorem and partial summation, as $`\delta<1`$. [Prime number theorem](https://dlmf.nist.gov/27.12)

## Lower bound from an isolated divisor

For an integer $`h`$ let $`I(h;\sigma)`$ count its divisors $`d`$ with no other divisor in $`(de^{-\sigma},de^\sigma]`$. Take $`\sigma=\log 40`$, and restrict to squarefree $`h\le M^{1/8}`$ with smallest prime factor greater than $`40`$, admitting $`h=1`$. For each such isolated $`d`$ choose a prime $`P`$ with

~~~math
                   M/2\lt Pd<2M/3.
~~~

For large $`M`$, $`P>h`$ and $`P<bM`$. Consider integers whose part supported on primes at most $`bM`$ is exactly $`3hP`$, including all valuations at those primes. These integers are odd and prime to $`31`$, with valuation one at three. Among the divisors of $`n/3`$ the only one in $`[M/3,bM]`$ is $`Pd`$. A prime from the remaining part exceeds $`bM`$, and every divisor of $`h`$ is smaller than $`M/3`$. A divisor $`Pd'`$ with $`d'\ne d`$ lies outside the interval by isolation and $`b<3/2`$. Pair each divisor $`e`$ of $`n/3`$ with $`3e`$. At $`e=Pd`$ their bits are one and zero because $`e<M`$ and $`3e>bM`$. At every other pair the two bits agree, either below $`M`$ or above $`bM`$. Thus $`f_n=1`$ on each specified set.

The density for a specified small-prime part is exactly

~~~math
      \frac1{3hP}\prod_{p\le bM}(1-p^{-1})\gg\frac1{hP\log M}.
~~~

These sets are disjoint because the largest prime in the specified part determines $`P`$ and the quotient then determines $`h`$. For fixed $`h`$, different isolated divisors give disjoint intervals for $`P`$. For each $`d`$, the sum of $`1/P`$ over its interval is $`\gg1/\log M`$, uniformly by the prime number theorem on a fixed-ratio interval, since $`M/d\ge M^{7/8}`$. It follows that

~~~math
 D\gg\frac1{(\log M)^2}
 \sum_{\substack{h\le M^{1/8}\\p\mid h\Rightarrow p>40}}
       \frac{\mu(h)^2 I(h;\log40)}h .
~~~

For this last sum use Ford's equation (5.5) with $`y=M`$, $`\alpha=1/8`$, $`g=1`$ and $`\sigma=\eta=\log40`$. The result explicitly restricts to squarefree $`h\le y^\alpha`$ with $`P^-(h)>e^\sigma`$ and uses $`I(h;\sigma)`$ from his equation (4.1). The parameter condition $`1/100\le\eta\le\gamma\log y`$ holds eventually because $`\eta`$ and the allowed positive $`\gamma`$ are fixed. With $`u=\eta/\log y`$, his lower bound is $`\gg u^{\delta-2}/(-\log u)^{3/2}`$. This gives $`\gg(\log M)^{2-\delta}/(\log\log M)^{3/2}`$ for the sum, proving the claimed density. [Ford, equations (4.1) and (5.5)](https://arxiv.org/pdf/math/0401223#page=29)
