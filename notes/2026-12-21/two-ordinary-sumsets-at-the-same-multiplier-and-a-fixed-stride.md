# Two ordinary sumsets at the same multiplier and a fixed stride

## A finite additive inequality

For an integer $Q\ge2$, take a prime $p$ of bit length $2Qm$ and $x$ of order strictly greater than $\sqrt p$ and at most $(p-1)/2$. In the additive group of the prime field form

~~~math
  B=\left\{\sum_{j=0}^{m-1}b_j x^{Qj}:b_j\in\{0,1\}\right\},
       \qquad A=B+xB+\cdots+x^{Q-1}B .
~~~

Thus $A$ uses every binary position through $Qm-1$. For a positive integer $k$, let $k\cdot B$ denote the sum of $k$ independent copies of the set $B$. In particular $Q\cdot B$ allows the digits $0,1,\ldots,Q$ at the $m$ selected positions. Put $K=2^{\lfloor\sqrt m\rfloor}$.

**Question.** For arbitrarily large fixed $Q$, at arbitrarily large $m$, does every such input satisfy

~~~math
       \boxed{\displaystyle
          |Q\cdot B|\ge(0.999(Q+1))^m
               \quad\Longrightarrow\quad |K\cdot A|>(5Q)^m\ ?}       \tag{1}
~~~

Here $K\cdot A$ allows digits from zero to $K$ at all $Qm$ positions. For sufficiently large $m$ it contains $Q\cdot B$. Thus the hypothesis already gives a lower bound with $0.999(Q+1)$ in place of $5Q$ in the base. The issue is a fixed factor in that base.

**Theorem.** An affirmative answer is equivalent to uniform exponential growth of ordinary binary subset sums. Under failure of growth, for **every** sufficiently large fixed $Q$ and **all** sufficiently large $m$, a positive fraction of the primes admit an $x$ for which

~~~math
       |Q\cdot B|\ge(0.999(Q+1))^m,\qquad
                      |K\cdot A|\le (4.5 Q)^m .                       \tag{2}
~~~

One can require simultaneously that $`|K\cdot A|\le\exp(m^{2/3})|A|`$. The positive fraction can depend on $Q$. A vanishing fraction of exceptional primes is therefore harmless in (1). One can also replace $K$ by any positive integer function fixed beforehand with $\ln K=o(m)$, keeping (1)–(2). The additional $\exp(m^{2/3})$ comparison uses the specified $K$.

The [largest loss per power](the-largest-loss-per-power-and-the-exact-bit-count.md#only-powers-with-nearly-all-words-distinct-can-maximize) uses a binary collision estimate when a powered reading is approaching its maximal support. Here we use the analogous estimate with a digit alphabet as large as the stride. We take a longer word at a fixed algebraic input. There is no imposed doubling condition in (1).

## A uniform digit bound at one algebraic multiplier

Let $\beta$ be an algebraic unit of Mahler measure $M>1$. At each of $m$ positions independently choose a uniform digit from $0,\ldots,Q$. The probability that two independent sums agree at $\beta$ is at most

~~~math
  \left(\frac{1+2\sum_{k\ge1}\exp(-(M^2-1)k^2/(2Q^2))}
                   {Q+1}\right)^m .                                  \tag{3}
~~~

Here is a proof using the [one-site argument for binary digits](../2026-12-18/a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md#conditional-distribution-of-a-common-endpoint). Let $`a_i`$ be the coordinate vector of $\beta^i$ in the power basis and $u$ the number of digits already chosen. Up to the degree, the collision probability is multiplied by $1/(Q+1)$ for each new digit by independence of the powers. For $u$ at least the degree, there is a linear functional $L$ with

~~~math
       L(a_u)=1,\qquad \sum_{i\lt u} L(a_i)^2\le1/(M^2-1).
~~~

Indeed put $`G=\sum_{i<u} a_i a_i^\top`$, $`s=a_u^\top G^{-1}a_u`$ and $`L(v)=a_u^\top G^{-1}v/s`$. The minimum squared norm of real coefficients representing $`-a_u`$ by the earlier columns is $s$. Appending the leading one gives a monic multiple of the minimal polynomial, of squared norm $1+s\ge M^2$ by Jensen's inequality and Parseval.

Write $p(y)$ for the sum probabilities through $u$ digits and $`f(y)=p(y)/\|p\|_2`$. Conditional on agreement, the common sum $Y$ has law $f^2$. Further condition on all digit differences $`k_i`$. Then the first digits remain independent, each uniform on an interval of integers of diameter at most $Q$ with mean $`(Q+k_i)/2`$. Since $`\sum k_i a_i=0`$, the conditional mean of $L(Y)$ is always $`h=(Q/2)\sum_{i<u} L(a_i)`$. Hoeffding's lemma gives

~~~math
            \mathbb E e^{t(L(Y)-h)}
                 \le\exp\left(\frac{t^2Q^2}{8(M^2-1)}\right)
~~~

also after forgetting the differences. In $`\sum_y f(y)f(y-ka_u)`$ insert opposite exponential weights with exponents $t(L(y)-h)/2$ and $`-t(L(y-ka_u)-h)/2`$. Their product is $e^{tk/2}$. Cauchy–Schwarz and optimization in $t$ give

~~~math
          \sum_y f(y)f(y-ka_u)\le
                      \exp(-(M^2-1)k^2/(2Q^2)).
~~~

The ratio of the new collision probability to the old is the average of these correlations against the difference of the two new digits. Each difference has probability at most $1/(Q+1)$. Multiplication proves (3).

For $M\ge4Q$ and $Q\ge2$, the exponent coefficient is at least $7.875$. The numerator in (3) is at most $`1+2/(e^{7.875}-1)<1/0.999`$. Thus Cauchy–Schwarz gives at least $(0.999(Q+1))^m$ distinct sums.

## Matching the measure to the number of copies

Under uniform growth the binary log count at $2Qm$ is at least $2cQm$ for some absolute $c>0$ and every sufficiently large $m$, since the order exceeds $2Qm$. Splitting into two halves gives $`\ln|A|\ge cQm>m\ln(5Q)`$ for all sufficiently large $Q$. This proves (1) under growth.

Suppose growth fails. The [least degree argument](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#an-excess-at-one-common-width) gives algebraic units $\alpha$ with arbitrarily small positive log measure $H$ and with degree preserved under every positive power. Fix any sufficiently large $Q$ and take $`QH<\ln(4.1/4)`$. Put

~~~math
       a=\left\lceil\frac{\ln(4Q)}{QH}\right\rceil,\qquad
       \theta=\alpha^a,\qquad h=\ln M(\theta)=aH .
~~~

Then $`4Q\le M(\theta^Q)=e^{Qh}<4.1Q`$. Fix this unit of degree $d$ while $m$ grows. By (3) the algebraic version of $Q\cdot B$ has the required lower bound at $\theta$.

At all $Qm$ positions, allowing digits up to $K$ gives an algebraic log count of at most

~~~math
                   Qm h+d\ln(8KQm).                                 \tag{4}
~~~

Indeed at a conjugate $\gamma$ the modulus of an output is at most $`KQm\max(1,|\gamma|)^{Qm}`$. In real coordinates, using two coordinates per complex pair, boxes of side $1/2$ separate distinct outputs by the nonzero integer norm of their difference. Multiplication of the box counts gives (4). Its right side is below $m\ln(4.5Q)$ eventually for $\ln K=o(m)$.

For the additional comparison with $A$, take $Q$ so large that $h\le1/100$. The [binary preservation estimate (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) from length one gives $`\ln|A|\ge Qm h-O(d)`$ at $\theta$. With the stated $K$, the excess of (4) over this lower bound is $`O_{d,Q}(\sqrt m+\ln m)<m^{2/3}`$ eventually.

## Keeping the full digit partition

Apply the [large-order reduction with a square root adjoined](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) to the fixed unit $\theta$, since $`2h<1`$. At every sufficiently large $m$, a positive fraction of the $2Qm$-bit primes admit a reduction $x$ of $\theta$ in the required order interval.

For clarity, we can keep the entire partition even at digit size $K$. Use $\max(K,Q)$ in (4) for this step. For each pair of distinct algebraic readings, the nonzero norm of the difference has log absolute value at most $`Qm h+d\ln(2\max(K,Q)Qm)=O_Q(m)`$ for late $m$. If the readings coalesce at any reduction then the prime divides this norm. The number of excluded primes of the prescribed size is therefore at most $`O_Q((4.5Q)^{2m})`$. This is negligible compared with $2^{2Qm}/(2Qm)$ for fixed sufficiently large $Q$. Algebraic equalities automatically reduce to equalities. All the asserted counts now hold in the prime field. This proves (2).

The missing step is to force the extra growth in (1) from the many different sums at stride $Q$. Counting the available digit words alone gives the lower bound by inclusion, with a factor of roughly five still needed in the base.
