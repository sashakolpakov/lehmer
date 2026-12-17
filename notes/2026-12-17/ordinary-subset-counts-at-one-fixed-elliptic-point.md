# Ordinary subset counts at one fixed elliptic point

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, $`x\in\mathbb F_p^\times`$ and $`a=(1,x,\ldots,x^{n-1})`$. Write $`Y`$ for the number of distinct binary subset sums and $`g=(\ln Y)/n`$. At the single point $`\tau=i`$, theta series on the original prime cycle give two measurements.

- Without a filter, a rational function of the usual coset theta series gives a positive real algebraic number $`B`$. The normalized logarithm $`b=n^{-1}\ln(2B)`$ satisfies $`g\le b`$. As $`g\to0`$,
~~~math
 b\le\frac{g}{2\ln2}\bigl(\ln(1/g)+\ln\ln(1/g)\bigr)+O(g).       \tag{1}
~~~
- With one angular Fourier mode applied to the one-coordinate theta series, the nearest integer to the resulting modular value at $`i`$ is exactly $`Y`$. The filter uses $`O(\sqrt n)`$ angles, independent of the multiplier and shared across all positions. Equivalently the input digits belong to two specified residue classes. The resulting functions can be taken on $`\Gamma_1(16p^2\ell^2)`$ with $`\ell=O(\sqrt n)`$.

Both assertions hold at every multiplier, without an order or density restriction. Equation (1) makes a positive lower bound on $`b`$ equivalent to a positive lower bound on $`g`$, uniformly over any prescribed family, including families whose multipliers vary with $`p`$. The exact result uses a different modular function from the unfiltered estimate. The earlier exact reading of the unfiltered cusp function uses a point whose height grows with $`p`$. [Coset theta functions and the earlier cusp reading](../2026-12-16/the-exact-ordinary-binary-support-as-a-cusp-value.md#the-modular-function)

## The unfiltered value at $`i`$

Write $`q=e^{2\pi i\tau}`$ and

~~~math
 \Theta_s(\tau)=
   \sum_{\substack{v\in(2\mathbb Z+1)^n\\a\cdot v=s\bmod p}}
          q^{\|v\|^2},\qquad
 T_s=\Theta_s\Big/\sum_{u\in\mathbb F_p}\Theta_u,\qquad
 B=\sum_{s\in\mathbb F_p}\frac{4^n T_s(i)}{1+4^n T_s(i)}.
~~~

The ratio $`T_s(i)`$ is the endpoint probability under independent odd digits with weights proportional to $`e^{-2\pi v^2}`$. The endpoints of sign words occupy precisely $`Y`$ syndromes, since the coordinate change from bits to signs acts by an invertible affine change on syndromes. Put $`Q=e^{-16\pi}`$ and $`f(u)=\sum_{k\ge0}u^{k(k+1)/2}`$. Each individual sign word has probability $`(2f(Q))^{-n}>4^{-n}`$. Every occupied syndrome therefore contributes at least $`1/2`$ to $`B`$. The scalar expression is symmetric in the syndromes and modular on $`\Gamma_0(16p^2)`$ by the coset transformation law.

Let $`N`$ count the endpoints of odd words satisfying $`\|v\|^2\le3n`$. Each contributes at most one, and together all endpoints outside this set contribute at most $`4^n\Pr(\|v\|^2>3n)`$. For a single digit $`V`$, one has $`\mathbb E e^{\pi V^2}\le2e^\pi`$ by dividing the two sums of Gaussian weights. Markov's inequality gives $`4^n\Pr(\|v\|^2>3n)\le(8e^{-2\pi})^n<1`$. Hence $`B\le N+1`$.

For any integer $`K\ge2`$, write each retained word as $`u+w`$, where $`w`$ consists of its entries of magnitude above $`K`$, with zeros elsewhere. The entries of $`u`$ lie in $`[-K,K]`$. After translating them by $`K`$, their binary digit planes show that their endpoints number at most $`Y^{\lceil\log_2(2K+1)\rceil}`$. To count the possible vectors $`w`$, use $`\eta=3\ln(2K)/K^2`$ and the bound

~~~math
 \#\{w\}
   \le e^{3n\eta}\left(1+2\sum_{j>K}e^{-\eta j^2}\right)^n
   \le \exp\!\left(Cn\frac{\ln(2K)}{K^2}\right).
~~~

Indeed the tail is at most $`\int_K^\infty e^{-\eta t^2}\,dt\le e^{-\eta K^2}/(2\eta K)`$. Multiplication of the two counts bounds $`N`$. For small $`g`$ take $`K=\lceil\sqrt{\ln(1/g)/g}\rceil`$. Then $`\ln(2K)/K^2=O(g)`$ and $`1/n\le g/\ln2`$ since $`Y\ge2`$. Taking logarithms proves (1). The constants do not depend on $`p,n,x`$.

## Rounding after a filter

For any of the filters below, let $`R_s`$ denote the endpoint probabilities conditional on passing that filter at $`i`$. All sign words pass with equal probability. If the conditional probability $`\epsilon`$ of a vector outside the sign words satisfies $`\epsilon\le1/(1024\cdot4^n)`$, set

~~~math
              C_n=16\cdot4^n,\qquad
              B_{\rm filt}=\sum_s\frac{C_nR_s}{1+C_nR_s}.            \tag{2}
~~~

Every sign-occupied syndrome has probability at least $`(1-\epsilon)/2^n`$. The total deficit of its summands from $`Y`$ is at most $`p2^n/(C_n(1-\epsilon))<1/8`$, since $`p\le2^n`$. All other summands together are at most $`C_n\epsilon\le1/64`$. Thus $`|B_{\rm filt}-Y|<1/4`$.

A single Fourier mode of the entire theta series gives one construction. At a positive integer $`L`$ replace each $`\Theta_s(i)`$ by

~~~math
 \frac1L\sum_{h=0}^{L-1} e^{-2\pi i hn/(8L)}\,
                  \Theta_s\!\left(i+\frac{h}{8L}\right).
~~~

Every odd word has $`\|v\|^2=n+8k`$ with $`k\ge0`$. The sum retains just $`k\equiv0\bmod L`$. Relative to the total weight of the sign words, the other retained words have total weight at most $`(2Q)^L f(1/2)^n<2^n(2Q)^L`$. This follows by summing the nonnegative coefficients of $`f(u)^n`$ from degree $`L`$ onward. Taking $`L=\lceil n/16\rceil+2`$ gives $`\epsilon\le1/(1024\cdot4^n)`$ since $`2Q<e^{-48}`$. Form the probabilities by dividing by the corresponding total retained weight. All the sample points have height one.

## Applying the same Fourier mode to each digit

Choose an odd prime $`\ell`$ with

~~~math
                 8\pi\ell(\ell-1)\ge n\ln4+\ln(2048n).                \tag{3}
~~~

Bertrand's postulate permits $`\ell=O(\sqrt n)`$. For $`n\to\infty`$ the prime number theorem allows $`\ell=(\sqrt{\ln4/(8\pi)}+o(1))\sqrt n`$. In the one-coordinate Jacobi theta series at each rational label $`u`$ keep the mode

~~~math
 K_\ell(u)=\frac1\ell\sum_{h=0}^{\ell-1}e^{-2\pi i h/(8\ell)}
     \sum_{v\ {\rm odd}}
        e^{2\pi i(i+h/(8\ell))v^2}e^{2\pi iuv}.
~~~

It retains exactly the odd integers with $`(v^2-1)/8\equiv0\bmod\ell`$. Since $`\ell`$ is an odd prime this is equivalent to $`v\equiv\pm1\bmod2\ell`$. The first surviving absolute digit after one is $`2\ell-1`$. Conditional on retention, the one-coordinate probability of such an excitation is at most $`2e^{-8\pi\ell(\ell-1)}`$. Indeed the numerator relative to the sign weights is at most the sum of $`e^{-8\pi k(k+1)}`$ for $`k\ge\ell-1`$, which has this geometric upper bound. The union bound over $`n`$ independently filtered coordinates and (3) give the required $`\epsilon`$.

In particular one may compute (2) from this single kernel on rational labels. The conditional endpoint probabilities are

~~~math
 R_s=\frac{1}{p\,K_\ell(0)^n}
      \sum_{a'=0}^{p-1}e^{-2\pi i a's/p}
                \prod_{j=0}^{n-1} K_\ell(a'x^j/p).
~~~

The same probability is the ratio of two theta series with digits in the two cosets $`\pm1\bmod2\ell`$. Substituting the variable $`\tau`$ for $`i`$ here, or directly in the coset sums, gives a meromorphic modular expression. Indeed each numerator is a sum of coset components for $`2p\ell\mathbb Z^n`$ with quadratic form $`\|v\|^2`$, of lattice level $`16p^2\ell^2`$. An unrestricted auxiliary odd coordinate may be appended to numerator and denominator in odd rank, putting both in even rank without changing the quotient. The integral-norm components have the same scalar on $`\Gamma_1(16p^2\ell^2)`$ by the coset transformation formula. The denominator is positive at $`i`$. The total-energy filter likewise specifies a union of cosets since squared norms modulo $`8L`$ are fixed by shifts by $`4L`$, and intersecting with a syndrome still gives a finite congruence condition. Both filtered expressions have rational expansions at infinity. Their finite values at $`i`$ are algebraic by complex multiplication. [Coset transformation formula, Proposition 4.5](https://www2.mathematik.tu-darmstadt.de/~scheithauer/papers/weil.pdf#page=14) · [Modular functions and complex multiplication](https://www.jmilne.org/math/CourseNotes/MF.pdf)

These estimates give an equivalent positive-growth test at the fixed elliptic point. A positive uniform exponential bound on the resulting values still requires control of the syndrome probabilities as the prime and multiplier vary.
