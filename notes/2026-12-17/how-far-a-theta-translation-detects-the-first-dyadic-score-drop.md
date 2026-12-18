# How far a theta translation detects the first dyadic score drop

Let $`G_n`$ minimize $`2^{\deg P}\|P^{[n]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The powered polynomial has the $`n`$th powers of the roots, with multiplicity. The norm sums the absolute coefficients. At $`n_j=64\cdot2^{j-1}`$ let $`r_j`$ be the ratio of $`G_{n_j}`$ to the degree-ten Lehmer polynomial's score at that same width. Put $`r_0=1`$ and let $`J`$ be the first index with $`r_J<1`$, allowing $`J=\infty`$. The arithmetic input is that $`r_j`$ is nonincreasing, equals one before the first loss, and satisfies

~~~math
                     r_{J+s}\le4^{1-2^s}\qquad(s\ge0)
~~~

after a loss. Indeed the degree bound and root squaring give $`r_{j+1}\le2^{-26}r_j^2`$ at any strict benchmark loss. The same statements hold with $`1/4`$ in place of $`2^{-26}`$ for $`r_j=\min(1,G_{n_j}e^{-\lambda n_j})`$ at any fixed $`\lambda>0`$. This second choice tests the lower bound $`e^\lambda`$ on all nontorsion unit measures. [Arithmetic persistence of the score ratios](where-the-theta-series-of-the-minimizing-scores-first-loses-positivity.md) · [Equivalence with the benchmark and certified prefix](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## A translation at the width of the Gaussian

For $`t>0`$ consider the generating function

~~~math
 F_t(u)=\sum_{k\in\mathbb Z}r_{|k|}\exp\!\left(-\tfrac12t(k-u)^2\right).
~~~

When all widths survive this is the classical periodized Gaussian. Equality with its value at an integer translate follows by reindexing, the elliptic translation law for the Gaussian-normalized Jacobi theta sum. For the actual unrestricted ratios and every integer $`m`$ one always has

~~~math
                  e^{-tm^2/2}\le \frac{F_t(m)}{F_t(0)}\le1.             \tag{1}
~~~

Approximate periodicity on translations $`m=o(t^{-1/2})`$ therefore holds on both branches. Use instead $`t=L^{-2}`$ and the integer translation $`m=L`$. Define $`R_L=F_{1/L^2}(L)/F_{1/L^2}(0)`$. Then

~~~math
 \begin{aligned}
 J=\infty&:\quad R_L=1\quad\text{for every positive integer }L,
 \\ J<\infty&:\quad
 \lim_{L\to\infty}2L^2\big(e^{1/2}R_L-1\big)
 =V,\qquad V=\frac{\sum_{k\in\mathbb Z} k^2r_{|k|}}{\sum_{k\in\mathbb Z} r_{|k|}}
 =\frac{J^2}{3}+O(J).
 \end{aligned}                                                        \tag{2}
~~~

After any drop the limiting translated ratio is exactly $`e^{-1/2}`$. The crossover satisfies estimates with absolute constants,

~~~math
 \begin{aligned}
 e^{1/2}R_L-1&\asymp \min(1,J^2/L^2) &&(4\le J<\infty,\ L\ge2),
 \\ 2L^2(e^{1/2}R_L-1)&=V+O(J^4/L^2) &&(L\ge J\ge4).
 \end{aligned}                                                        \tag{3}
~~~

For the benchmark, an independent proof that $`L^2(R_L-e^{-1/2})`$ is unbounded along one integer sequence would exclude every first drop. For the capped scores the same estimate at one fixed $`\lambda>0`$ would prove a positive gap. The lower bound in (1) leaves this gain open.

## Proof

Pair the terms at $`k`$ and $`-k`$ to get

~~~math
 \frac{F_t(m)}{F_t(0)}
 =e^{-tm^2/2}\,
 \frac{\sum_k r_{|k|}e^{-tk^2/2}\cosh(tmk)}
      {\sum_k r_{|k|}e^{-tk^2/2}} .                                    \tag{4}
~~~

This gives the lower bound. For the upper bound the symmetric decreasing weights are a positive mixture of the indicators of the centered integer intervals $`[-a,a]`$, together with a possible constant. Each interval sum is largest at $`m=0`$ among integer translates. A shift from $`m\ge0`$ to $`m+1`$ removes the summand at distance $`|a-m|`$ and adds one at distance $`a+m+1`$. The constant sequence has exact periodicity. This proves (1). [Jacobi theta functions and their periods](https://dlmf.nist.gov/20.2)

After a drop the tail bound gives finite moments of all orders. Use $`2L^2(\cosh(k/L)-1)\to k^2`$ in (4). The function $`f(v)=e^{-v^2/2}(\cosh v-1)`$ is bounded above by $`Cv^2`$ on the real line, so a constant times $`k^2r_{|k|}`$ dominates the scaled summands. Dominated convergence gives the moment ratio in (2). Its denominator is $`2J+O(1)`$ and its numerator is $`2\sum_{k=1}^{J-1}k^2+O(J^2)`$, with absolute constants from the tail.

For (3) first take $`J\le L`$. The denominator in (4) is comparable to $`J`$ by retaining the prefix and bounding the tail. On $`|v|\le1`$ one also has $`f(v)\ge cv^2`$. The full second moment before normalization is $`O(J^3)`$ and the indices $`1,\ldots,J-1`$ alone contribute a constant times $`J^3`$. This proves the first estimate on this range. For the error estimate use $`|2f(v)-v^2|\le C v^4`$ on the real line and $`\sum_k k^4r_{|k|}=O(J^5)`$. The denominator differs from $`\sum_k r_{|k|}`$ by $`O(J^3/L^2)`$. Dividing gives the second estimate. If $`J>L`$, retain $`\lceil L/2\rceil\le k\le L`$ in the numerator of (4) after subtracting one from the hyperbolic cosine. This contributes at least $`cL`$, and the full Gaussian bounds the denominator by $`1+\sqrt{2\pi}L`$. The upper bound follows from (1).

The separate parity product has the level-31 modular benchmark $`\Delta(z)/\Delta(31z)`$. The level comes from the multiplicative orders of the roots of the benchmark polynomial modulo two. The translation estimate above retains the actual score ratios throughout. [Parity product and modularity dichotomy](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Unshifted Jacobi inversion of the ratios](../2026-12-15/jacobi-inversion-and-three-fourier-moments-for-the-first-graeffe-drop.md)
