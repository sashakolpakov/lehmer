# Near-full prime support after a logarithmic correction to the predicted width

For an odd prime $`p`$ and $`x\in\mathbb F_p^\times`$, let $`Y_j`$ count distinct sums of subsets of $`1,x,\ldots,x^{j-1}`$. Put $`n=\lceil\log_2p\rceil`$, $`Y=Y_n`$, $`g=(\log Y)/n`$, $`m=\lceil(\log p)/g\rceil`$ and $`L=\lceil\log_2n\rceil`$. Unsubscripted logarithms are natural. Each of the following two tests on finite cyclic subset sums detects any failure of a uniform Mahler gap.

~~~math
 \begin{aligned}
 (p-Y_{m+L^2})^{2n}Y^{L^2}&\le p^{2n},
 \\ 2^{L^2}(p-Y_{m_+})&\le p,\qquad
     m_+=\min\{j:Y^j\ge(p\,2^{2L^2})^n\}.
 \end{aligned}                                                        \tag{1}
~~~

In both tests one may compute $`m=\min\{j:Y^j\ge p^n\}`$. The second test requires a prescribed occupied fraction at least $`1-2^{-L^2}`$ for every passing multiplier. It adds $`O(L^2/g)`$ positions to the predicted width, a proportion $`O(L^2/\log p)`$ of that width. On each passing set, without any order restriction, one has

~~~math
                 \liminf_{p\to\infty}g\log n\ge\frac{\pi^2}{6e}.
                                                                         \tag{2}
~~~

A positive absolute lower bound for $`g`$ on either set would imply the uniform gap. The stronger accuracy in (1) comes from applying an additive large sieve to the uniform distribution on distinct algebraic sums. The previous divisor sieve gives a fraction of the field at least $`n^{-l(n)}`$ at the original $`m`$. [Divisor sieve, split-prime witnesses and support deficit](how-many-distinct-subset-sums-survive-at-the-predicted-covering-width.md)

## The fraction of missing residues

Fix a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ with $`0<H=\log M(\alpha)<\log2`$. Let $`K_j`$ count its distinct native binary sums, $`s=\inf_j(\log K_j)/j`$ and $`u`$ be the number of its conjugates on the unit circle. All estimates on prime reductions in this section hold at every scalar root of its minimal polynomial outside the stated exceptional rational primes. For any prescribed nonnegative integer increment $`w=w(n)=o(n)`$ one has

~~~math
       1-Y_{m+w}/p
       \ \ll_\alpha\ n^{1+u\log(2)/s}\log(n)\,\exp(-s w)               \tag{3}
~~~

outside $`O_\alpha(X/(\log X\log\log X))`$ primes per dyad $`X<p\le2X`$, for sufficiently large $`X`$ depending also on the increment. In particular any increment $`w/\log n\to\infty`$, $`w=o(n)`$, gives an occupied fraction tending to one there, with missing fraction at most $`\exp(-(s-o(1))w)`$. An increment $`w=\lceil C_\alpha\log n\rceil`$ also suffices when $`s C_\alpha>1+u\log(2)/s`$.

Indeed the native carry estimate and submultiplicativity give $`sj\le\log K_j\le sj+u\log(j+1)+O_\alpha(1)`$. For all sufficiently large reducing primes $`Y=K_n`$ since $`n^d e^{(n-1)H}<p`$ excludes every extra signed relation at that width by its nonzero resultant. Consequently $`g=s+O_\alpha(\log n/n)`$, $`g\ge s`$, and $`ms\ge\log p-D\log n-O_\alpha(1)`$ with $`D=u\log(2)/s`$. The native atom bound gives $`2s\ge1-e^{-2H}>H`$. For the strict inequality use concavity of $`1-e^{-2H}-H`$, which is zero at zero and positive at $`\log2`$. [Native carry bound and measured width](how-many-distinct-subset-sums-survive-at-the-predicted-covering-width.md#a-tolerance-depending-only-on-the-bit-width) · [Native atom bound](an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision)

Place mass $`1/K_j`$ on each distinct endpoint in the ring of integers of $`\mathbb Q(\alpha)`$ and call this measure $`\nu_j`$. Its squared mass sum is exactly $`1/K_j`$. In real and imaginary embedding coordinates its support has a rectangular box with product of radii $`V_j\le C_\alpha(1+j)^d e^{jH}`$, all radii at least one. Outside the finitely many ramification and order-index primes, a scalar root corresponds to a degree-one prime ideal. At such an ideal let $`\widehat\nu_{j,x}`$ be the Fourier transform after reduction, using additive characters and the probability normalization. The rectangular additive large sieve gives

~~~math
 \sum_{X\lt p\le2X}\ \sum_{x:P_\alpha(x)=0}
     \ \sum_{\xi\ne0}|\widehat\nu_{j,x}(\xi)|^2
     \ \ll_\alpha\ (X^2+V_j)/K_j .                                    \tag{4}
~~~

This inequality holds for arbitrary weights on the native box. Its proof separates the nontrivial additive characters in the trace dual using the ideal norm and applies Poisson summation to a rectangular majorant. Each inner sum equals $`p\sum_y\nu_{j,x}(y)^2-1\ge p/Y_j(x)-1\ge1-Y_j(x)/p`$ by Parseval and Cauchy–Schwarz. [Rectangular additive large sieve, formula (2)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#a-rectangular-additive-large-sieve)

In each dyad there are at most two $`n`$. With $`n`$ fixed, $`g`$ is fixed and the number of possible $`m`$ is at most $`2+(\log2)/s`$. At each resulting width $`j=m+w(n)`$ one has $`V_j\le X^{H/s+o(1)}=o(X^2)`$ and $`K_j\gg_\alpha X e^{sw}n^{-D}`$. Thus the left side of (4) is $`O_\alpha(Xe^{-s w}n^D)`$. Markov's inequality at threshold $`n^{D+1}\log(n)e^{-sw}`$ now proves (3), even after taking the union over these boundedly many widths. The same proof applies if $`w`$ also depends on the measured $`Y_n`$, because that is fixed at each natural width for this source, or if ceilings add only boundedly many possible values.

## Locating the first width with a prescribed occupied fraction

Write $`b(v)=\min\{j:K_j\ge v\}`$ and, for a fixed $`0<t<1`$, let $`t_p(x)`$ be the first width at which $`Y_j(x)\ge tp`$. On the same fixed-source hypotheses,

~~~math
 b(p)-O_{\alpha,t}(1)\le t_p(x)\le b(p)+
       \frac{\log\log p+(u+2)\log\log\log p}{s}+O_\alpha(1).           \tag{5}
~~~

The lower bound holds at every reducing prime, and the upper bound outside $`O_\alpha(X/(\log X\log\log X))`$ primes per dyad for sufficiently large $`X`$ depending also on $`t`$. This locates the first macroscopic occupation relative to the actual native crossing even when its finite-width polynomial correction is unknown.

For all positive $`j,k`$ the carry comparison gives $`K_{j+k}\ge K_j e^{sk}/[C_\alpha(1+k)^u]`$. A fixed sufficiently large $`k`$ therefore takes $`K_j`$ up by a factor at least $`\max(2,1/t)`$. Since $`Y_j\le K_j`$, the lower bound follows, and $`b(2X)-b(p)=O_\alpha(1)`$ throughout the dyad. Choose the common width $`j=b(2X)+k_X`$ with $`k_X`$ the ceiling of the fraction in (5) evaluated at $`2X`$. Then $`K_j\gg_\alpha X\log X(\log\log X)^2`$. Also $`j\le(\log(2X))/s+O_\alpha(\log\log X)`$, giving $`V_j=o(X^2)`$ as before. Formula (4) at this single width shows that even $`1-Y_j/p\le1/\log\log X`$ outside $`O_\alpha(X/(\log X\log\log X))`$ primes. This proves (5). [Two-block carry proof](../2026-12-12/how-two-block-carries-bound-the-upper-edge-of-the-ordinary-graph.md#the-size-of-the-carry-set-at-a-fixed-source)

There is an exact logarithmic correction at a fixed Salem number $`1<\lambda<\sqrt2`$. Put $`H=\log\lambda`$ and $`D_\lambda=(d-2)(\log(2)/H-1)`$. All sufficiently large scalar reductions satisfy

~~~math
                   t_p(x)=m+(D_\lambda/H)\log n+O_{\lambda,t}(1).
                                                                         \tag{6}
~~~

Indeed $`K_j\asymp_\lambda j^{d-2}e^{jH}`$ and $`mH=\log p-[(d-2)\log(2)/H]\log n+O_\lambda(1)`$. The native upper bound forces the width in (6) up to a bounded negative error even to reach $`tp`$. The all-ideal covering theorem gives every residue at width $`(\log p-(d-2)\log\log p)/H+O_\lambda(1)`$, proving the upper bound. Thus a correction $`o(\log n)`$ to $`m`$ cannot produce a fixed positive occupied fraction at this source. [Native support at the measured width](how-many-distinct-subset-sums-survive-at-the-predicted-covering-width.md#exact-recovery-of-a-salem-degree-from-the-two-counts) · [Complete binary window at every small Salem quotient](../../research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md)

## What the two finite tests retain

At the fixed source the first test of (1) asks that the missing fraction be at most $`\exp(-gL^2/2)`$. This follows from (3), since $`g\to s>0`$ and $`\log n=o(L^2)`$. For the second, $`m_+-m=2(\log2)L^2/g+O(1)`$. Its missing fraction is at most $`\exp(-(2-o(1))(\log2)L^2)`$ by (3). Hence both tests hold simultaneously outside density-zero primes for every fixed source of sufficiently small positive log measure. Split primes supply positive density, and, if desired, all roots of order at most $`p^{1/3}`$ may be discarded at density zero. Choosing the prime after the source produces witnesses to both tests if units of log measure tending to zero exist.

Conversely suppose $`g\to0`$ on either passing set. In the first test $`g\ge(\log2)/n`$ gives $`Y_{m+L^2}/p\ge1-e^{-gL^2/2}\gg1/n`$. In the second the fraction is at least one half. Both tested widths $`j`$ satisfy $`j/m\to1`$ uniformly in $`g`$. If the order $`r`$ were $`O(ng)`$ along a subsequence, counting the choices of occupancies in the residue classes of exponents would give $`\log Y_j\le r\log(1+j/r)=o(\log p)`$, a contradiction. Thus $`r/(ng)\to\infty`$, and the measured dissociation-rank inverse gives nontorsion units of log measure $`O(g)`$. [Order reduction and native inverse](a-two-width-support-test-for-geometric-subset-sums.md#why-this-restriction-suffices)

Finally suppose $`\limsup g\log n=c<\pi^2/(6e)`$ on a subsequence. In the support-deficit proof there is a marked factor of degree $`d=O(ng/\log(1/g))`$ with $`\liminf(g/d)(\log p-\log Y_m)\ge(\log2)\log3-c>0`$. For a cyclotomic factor the box bound gives $`\log Y_j\le d\log(6j)=o(\log p)`$ at both enlarged widths, because $`\log j=O(\log n)`$. For a nontorsion factor $`H=O(g)`$ and Voutier's bound gives $`d\ge\exp(c' g^{-1/3})/3`$ for absolute $`c'>0`$. Since $`Y_j\le2^{j-m}Y_m`$ and the passing tests give $`\log(p/Y_j)=O(\log n)`$, either test yields $`(g/d)\log(p/Y_m)\ll(L^2+g\log n)/d=o(1)`$. This contradicts the positive deficit and proves (2). The conclusion controls $`g\log n`$. The absolute positive lower bound on $`g`$ remains open. [Optimized support-deficit estimate](how-many-distinct-subset-sums-survive-at-the-predicted-covering-width.md#the-unconditional-rate-on-the-passing-set)
