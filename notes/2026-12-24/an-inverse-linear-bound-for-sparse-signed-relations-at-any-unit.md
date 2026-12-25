# An inverse linear bound for sparse signed relations at any unit

## A bound for each individual root

Fix $`0<\epsilon\le1/4`$ and $C\ge1$. Take a nonzero integral Laurent polynomial $F$ with $k\ge2$ terms, exponent span $M$ and sum of absolute coefficients $L$. Suppose $\alpha$ is any nontorsion algebraic unit with $F(\alpha)=0$. Let $d=[\mathbb Q(\alpha):\mathbb Q]$, $H=\ln M(\alpha)$ for the Mahler measure of its minimal polynomial and $h(\alpha)=H/d$ for the absolute logarithmic height.

**Theorem.** We have

~~~math
       \boxed{\displaystyle
          L\le C k^{5/4-\epsilon}\quad\Longrightarrow\quad
                     M h(\alpha)\ge c_{\epsilon,C}/k .}              \tag{1}
~~~

In particular every relation with coefficients in $`\{0,1,-1\}`$ satisfies $H\gg d/(kM)$. The constants do not depend on the degree, the gaps, the multiplicity of the root or the number of other factors. In the signed case the gain over the inverse square in [Chen, Lemma 5.2](https://hexagonmath.org/pdf/2612.04014v1#page=12) is a factor of order $k$. That lemma allows unrestricted coefficient sizes. The [inverse square for the whole polynomial](../2026-12-22/an-inverse-square-bound-in-the-number-of-terms.md) uses no ratio of degrees but counts all factors together.

## Many nonzero tests with prime exponents

Remove the initial monomial so that $F$ has degree $M$ and nonzero constant coefficient. Put $`b=\mathop{\mathrm{ord}}_\alpha F`$, so $`1\le b<k`$ by Vandermonde. Let

~~~math
                 Q=A b k\ln(2k)
~~~

with $A$ a sufficiently large constant depending only on $C$. Then

~~~math
      \#\{p\in[Q,4Q]:p\text{ prime},\ F(\alpha^p)\ne0\}
                                     \gg Q/\ln(4Q).                 \tag{2}
~~~

Indeed, the [elementary prime bounds](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides) give log weight at least $Q$ on this interval for large enough $Q$. By the [prime count for one sparse polynomial](how-many-prime-powers-of-a-root-are-roots-of-the-same-sparse-polynomial.md#a-bound-for-the-primes), the excluded primes have log weight

~~~math
          \ll b k\ln(8kQ)+k\ln L
          \ll_C b k\big(\ln(2k)+\ln A\big).
~~~

This is at most $Q/2$ by taking $A$ large. These bounds are simultaneous in $k,b$.

## The factor from multiplicity

Write $P$ for the monic minimal polynomial of $\alpha$. Then $P^b$ divides $F$ in $\mathbb Z[X]$. At every prime $p$, the congruence $P(\alpha^p)\equiv P(\alpha)^p\pmod{p\mathbb Z[\alpha]}$ gives

~~~math
                          F(\alpha^p)\in p^b\mathbb Z[\alpha].
~~~

For every prime counted in (2) the absolute norm is therefore at least $p^{bd}$. Put $\theta=M h(\alpha)$. For $`z_\sigma=\sigma\alpha`$, averaging over all embeddings, the arithmetic-geometric mean inequality gives

~~~math
       \mathbb E_\sigma
          \frac{|F(z_\sigma^p)|^2}{\max(1,|z_\sigma|)^{2Mp}}
                        \ \ge\ p^{2b}\exp(-2p\theta).                \tag{3}
~~~

Assume $\theta\le c/k$ with $`0<c\le1`$ to be chosen. Apply the [mean square estimate (5)](a-mean-square-bound-for-dilates-of-a-sparse-relation.md#coefficient-concentration-at-a-relation) over all exponents through $4Q$. By (2) and (3),

~~~math
           Q^{2b} e^{-8Q\theta}
              \ll \ln(4Q)\,\frac{\ln^2(2k)}{\sqrt k}\,L^2
              \ll_C k^{2-2\epsilon}\ln^3(2k).                        \tag{4}
~~~

Take $c\le\epsilon/(16A)$. The left side is at least $k^{2b}(2k)^{-\epsilon b/2}\ge k^{2-\epsilon}$, impossible for sufficiently large $k$. For the remaining bounded $k$ take a larger fixed $A$ for these $k$ so $Q\ge 2 L$. For a prime in (2), (3) and the trivial upper bound $L^2$ give $\theta\ge(\ln2)/(4Q)$. This proves (1).

The same multiplicity that increases the necessary size of the test primes also increases their contribution to the norm. Dropping it from (3) would leave the argument for repeated roots incomplete.

## What this forces in a prime cycle

Take an odd prime $p$, put $`n=\lceil\log_2 p\rceil`$ and let $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Write

~~~math
         S_m=\ln\left|\sum_{i=0}^{m-1}\{0,x^i\}\right|,\qquad
                           s=S_n/n .
~~~

For $1\le M\le n$ suppose a signed relation $F(x)=0\bmod p$ of span $M$ uses $k$ nonzero coefficients in $`\{-1,1\}`$. Then

~~~math
           \boxed{\displaystyle
              s\gg\frac{S_M}{kM\ln(2M)} .}                           \tag{5}
~~~

In particular take the earliest binary collision, that is, the least $M$ such that two subsets of $0,\ldots,M$ have equal sums. Such an $`M<n`$ exists since $2^n>p$. After cancelling the common positions their difference has span $M$ by minimality and $`S_M=M\ln 2`$. Thus for **every** collision at that first length, writing $k$ for the size of its symmetric difference,

~~~math
                           S_n\gg\frac{n}{k\ln(2M)} .                 \tag{6}
~~~

To prove (5) we may assume $s$ sufficiently small and $s\ln(2k)$ less than a sufficiently small constant. Otherwise $`S_M\le M\ln 2`$ suffices since $k\le M+1$. The [all-prime inverse (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) gives a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$, degree $d\ll ns/\ln(1/s)$ and log measure $H\le 2s$. The finitely many small primes outside that result are covered by decreasing the constant in (5).

We have $P\mid F$ after removing the initial monomial. Otherwise the resultant is a nonzero multiple of $p$, while its log magnitude is at most $`d\ln k+MH<\ln p`$ by the two smallness conditions. Apply (1) to a root $\alpha$ of $P$ to get $d\ll kMH$. Every equality at $\alpha$ reduces to one at $x$. Boxing the conjugates of the binary sums at $\alpha$ gives

~~~math
                        S_M\le M H+O(d\ln(2M)).
~~~

Indeed at each embedding $\sigma$ the modulus is at most $`M\max(1,|\sigma\alpha|)^M`$. Distinct sums differ by a nonzero algebraic integer, so boxes of side $1/4$ in the real and complex coordinates separate them by the norm bound. Count each complex pair with two real dimensions. Substitution proves (5).

## One collision repeated at prime dilations

There is also a test requiring no degree or multiplicity input from a number field. Use the same signed relation and multiply it by a Laurent unit to start at exponent zero. Write $a$ for the multiplicity of its root $x$ in $`\mathbb F_p`$. For **any** $Y\ge2$ at least one of the following holds, with absolute constants.

~~~math
  \begin{aligned}
   &\sum_{\substack{\ell\le Y\ \mathrm{prime}\\F(x^\ell)=0\bmod p}}
                          \ln\ell\ \ll a k\ln(2kY),
   \\ &s\gg \min\left\{1,\frac{n}{YM},
                          \frac{\ln\ln(3k)}{\ln(2k)}\right\}.
  \end{aligned}                                                       \tag{7}
~~~

Indeed if the lower bound fails with a sufficiently small constant, the same inverse applies and $`d\ln k+YM H<\ln p`$. This uses $s\ln k/\ln(1/s)$ small, which follows from the last entry of the minimum by monotonicity, first for large $k$ and then for bounded $k$. The resultant argument lifts **every** indicated relation to $F(\alpha^\ell)=0$, as well as $F(\alpha)=0$. Its multiplicity $b$ in characteristic zero satisfies $b\le a$, since $P^b\mid F$ reduces modulo $p$ and the reduction of $F$ is nonzero. Apply the prime count to obtain the first alternative.

Estimate (6) still loses a logarithm even when $k$ is bounded, and (7) requires many dilations of the same collision to give its growth alternative. A positive absolute rate for all eligible multipliers is open.
