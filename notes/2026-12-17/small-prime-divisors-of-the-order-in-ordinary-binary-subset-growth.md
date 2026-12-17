# Small prime divisors of the order in ordinary binary subset growth

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`Y_n(x)`$ the number of distinct ordinary subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Write $`r=\mathop{\mathrm{ord}}_p(x)`$ and $`R=r/n`$. At every prime with $`R\to\infty`$, uniformly in the individual multiplier, one has

~~~math
 \ln Y_n(x)\ \ge\ (2\ln2-o(1))\,\frac{n^2}{r}
     \max_{s\mid r,\ s\le R\ln R}\frac{s}{\varphi(s)}.                 \tag{1}
~~~

In particular the factor multiplying $`n^2/r`$ can grow without bound. It is at least the product of $`(1-1/\ell)^{-1}`$ over primes $`\ell\mid r`$ with $`\ell\le (\ln R)/(2\ln\ln R)`$ for sufficiently large $`R`$. Their product as integers is at most $`y^y\le R`$ where $`y=(\ln R)/(2\ln\ln R)`$. In the logarithmic range $`n\le r\le K n`$ the earlier estimate $`\ln Y_n(x)\gg\min(r,n^2/r)`$ already gives a positive exponential rate for each fixed $`K`$. [Earlier all-prime estimate for ordinary support and min-entropy](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md)

## The cost of forcing a divisor of the order

Put $`g=(\ln Y_n(x))/n`$. For sufficiently small $`g`$ the all-prime inverse supplies an irreducible nontorsion unit polynomial $`P`$ reducing to zero at $`x`$. If $`d=\deg P`$, $`H=\ln M(P)`$ and $`v=\ln(1/g)`$, it gives, with an absolute constant $`C`$,

~~~math
 H+\frac dn(v-\ln v-C)\le g+O(g^3).
~~~

In particular $`H\to0`$ with $`g`$, and $`P`$ is reciprocal for sufficiently small $`g`$ by Smyth's lower bound for nonreciprocal units. [Simultaneous estimate for degree and measure](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

For any $`s\mid r`$ write $`D=s/\varphi(s)`$, $`B(X)=\Phi_s(X^{r/s})`$ and $`L_s=\ln\|\Phi_s\|_1`$. Its degree is $`r/D`$, and $`L_s\le\varphi(s)\ln2`$ by multiplying the coefficient norms of the unit-circle linear factors. The resultant with $`P`$ is a nonzero integer because all roots of $`B`$ are torsion. Both $`x`$ and $`x^{-1}`$ are common roots modulo $`p`$, distinct once $`r>2`$. The cokernel of multiplication by $`B`$ on $`\mathbb F_p[X]/(P)`$ maps onto the two independent residue evaluations, hence the integer determinant is divisible by $`p^2`$. The bound on each conjugate gives

~~~math
               \frac{2\ln p}{n}\le\frac RD H+\frac dn L_s.              \tag{2}
~~~

The same divisor test occurs for near-maximal frequencies. Here the inverse estimate pays for its coefficients out of the degree term of the ordinary support bound. [Cyclotomic divisors in the near-maximal frequency estimate](../2026-12-14/near-maximal-frequency-counts-at-orders-with-small-totient.md#the-finite-resultant-test)

Take a maximizing $`s`$ from (1). Sorting its distinct prime divisors gives $`D\le1+\log_2 s`$: the $`j`$th divisor is at least $`j+1`$, and multiplying $`(j+1)/j`$ telescopes. If $`Rg/D`$ grows without bound, (1) follows immediately. On any subsequence where it is bounded, $`g=O((\ln R)/R)`$ and $`v\ge\ln R-\ln\ln R-O(1)`$. Thus for all sufficiently large $`R`$ on that subsequence,

~~~math
 v-\ln v-C\ \ge\ (\ln2)\ln R\ \ge \frac{s\ln 2}{R}\ \ge\ \frac{D L_s}{R}.
~~~

Insert this into (2) and use the simultaneous inverse bound to obtain $`2\ln p/n\le (R/D)(g+O(g^3))`$. Since $`\ln p/n\to\ln2`$ and $`g\to0`$ on the subsequence, (1) follows. This proof uses every prime supporting the prescribed order.

## Comparison at actual primes of primorial order

Take primorials $`r=\prod_{\ell\le z,\ \ell\ {\rm prime}}\ell`$ and set $`X=2^{r/\ln r}`$. For all sufficiently large such $`r`$, Siegel–Walfisz supplies a prime $`p\in[X,2X]`$ congruent to $`1`$ modulo $`r`$, since $`r\le(\ln X)^2`$. Every element of order $`r`$ there has $`R\sim\ln r`$. All primes up to $`y=(\ln R)/(2\ln\ln R)`$ divide $`r`$ for large $`z`$; indeed $`\ln r\le z\ln z`$. Their Euler product is at least $`\sum_{k\le y}1/k\ge\ln y`$, by expanding the product into reciprocals. Consequently every generator at this order satisfies

~~~math
              \ln Y_n(x)\ge (2\ln2-o(1))\frac{n^2}{r}\ln\ln R .
~~~

The earlier cyclotomic-divisor argument already proves a gain of order $`\ln\ln R`$ on this primorial family. A later integer sieve gives the stronger bound $`\ln Y_n(x)\gg (n^2/r)\ln R`$ here, and proves it also for min-entropy. Formula (1) supplies the explicit leading lower-bound constant $`2\ln2`$ for its divisor maximum at every order. A uniform positive rate for all larger orders remains open. [Earlier divisor bound, equation (5)](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#a-gain-at-orders-with-many-small-prime-factors) · [Stronger sieve at the original width](../2026-12-16/sieving-cyclotomic-relations-at-the-original-binary-width.md) · [Siegel–Walfisz for primes in progressions](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes2.pdf#page=11)
