# When a binary product at a fractional power forces growth at the original multiplier

For an odd prime $`p`$ put $`m=\lceil\log_2p\rceil`$ and $`Q=\ln p`$. Write $`A_j(x)`$ for the set of sums of subsets of $`1,x,\ldots,x^{j-1}`$ in the prime field. Fix a positive integer $`s`$. On a density-one set of primes the following implication holds at **every** nonzero multiplier.

```math
  u,v\in A_{s m}(x),\qquad 2uv=1
     \quad\Longrightarrow\quad
  \ln |A_m(x)|\ge \frac{Q}{2s}-O_s\!\left(\frac{Q}{\ln Q}\right).       \tag{1}
```

At the natural width, a single solution certifies $`p^{1/2-o(1)}`$ distinct ordinary subset sums. The digits of both factors may depend arbitrarily on the multiplier and the prime.

## From ordinary sums in the field to a bounded list of integral units

Work on the dyad $`X=2^j<p\le 2X`$ and put $`S=\ln X`$, so $`m=j+1`$ throughout. Let $`T=\sqrt X/S^A`$ with $`A`$ an absolute constant to be chosen. Write $`Y=|A_m(x)|`$. For $`Y\le T`$, two independent fair words on the first $`l=\lceil\log_2(2T)\rceil`$ sites coincide in the field with probability at least $`1/Y`$. They are identical words with probability $`2^{-l}\le1/(2T)`$. Every nonzero difference that vanishes at $`x`$ gives at least one marked factor $`P`$, meaning an irreducible monic integer polynomial dividing the difference, after removing its initial monomial, with $`P(x)=0`$ modulo $`p`$. Each such factor defines a unit, has degree less than $`l`$, and has Mahler measure at most $`\sqrt l`$ by Parseval, Jensen's formula and multiplicativity.

For any such $`P`$ fix a complex root $`\alpha`$, and choose two independent draws uniform among the $`R=|A_m(\alpha)|`$ distinct algebraic values. At each marked pair let $`e(P;p,x)`$ be the probability that different values agree after reduction. For each nonzero native difference its absolute norm is a positive integer with logarithm at most $`d\ln(2m)+m\ln M(P)`$, where $`d=\deg P`$. A modular merger forces $`p`$ to divide that integer, and $`P`$ has at most $`d`$ marked roots at each prime. Averaging over the draws gives, for some absolute $`B`$,

```math
      \sum_{X\lt p\le 2X}\ \sum_{P(x)=0\bmod p} e(P;p,x)\le S^B .
```

Set $`q=T S^{B+5}/X`$. Count the pairs with $`Y\le T`$ at which every marked factor of every nonzero returning difference in the first $`l`$ sites has $`e>q`$. A random pair of fair prefixes gives such a difference with probability at least $`1/(2T)`$ at each counted pair. For each realized nonzero difference the number of such pairs is at most $`l S^B/q`$ by summing over its factors. Thus at most $`2T l S^B/q=O(X/S^4)`$ exceptional pairs arise across the dyad. Delete their primes. For every remaining $`Y\le T`$ there is a marked factor with

```math
       \frac1Y\le\frac1R+q,\qquad Y\le R\le \frac{Y}{1-Yq}.
```

The first inequality is Cauchy–Schwarz on the reduced distribution. Taking $`2A>B+6`$ gives $`Tq=o(1)`$, so $`R\le(1+o(1))Y`$ simultaneously for all these pairs. [Marked-factor averaging](positive-continued-fraction-words-on-the-original-prime-subset-sums.md#how-many-primes-can-identify-different-native-words)

These factors have $`M(P)\le2`$. Indeed for a nontorsion factor the finite binary collision estimate at Gaussian scale one gives

```math
  \frac{\ln R}{m}\ \ge
  \ \ln\frac{\sum_{j\in\mathbb Z}\exp(-j^2)}
           {\sum_{j\in\mathbb Z}\exp(-M(P)^2 j^2)}.                    \tag{2}
```

The right side increases with $`M(P)`$ and exceeds $`0.53`$ at $`M(P)=2`$, whereas $`\ln R/m\le(\ln2)/2+o(1)`$. Cyclotomic factors have measure one. Consequently the number of possible $`P`$ is $`\exp(O(S/\ln S))`$. [Finite Gaussian collision bound, formula (3)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md) · [Fixed-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

The $`s`$ consecutive length-$`m`$ blocks give $`|A_{sm}(\alpha)|\le R^s`$. For any native product $`w=uv`$ at width $`sm`$, $`2w-1`$ is nonzero because $`w`$ is an algebraic integer. Its absolute norm has logarithm at most $`d\ln(2(sm)^2+1)+2sm\ln M(P)=O_s(S\ln S)`$. If the product reduces to $`1/2`$ at any marked root, $`p`$ divides that norm. Now restrict to the factors with $`R\le U=X^{1/(2s)}\exp(-L S/\ln S)`$, where $`L`$ is sufficiently large in terms of $`s`$ and the absolute catalogue constant. Each contributes at most $`U^{2s}`$ possible products. Over all labels their norms have at most $`\exp(O(S/\ln S)) U^{2s} O_s(\ln S)=o(X/S)`$ dyadic prime divisors. At each surviving mark with $`Y\le U/2`$ the preceding lift applies because $`U/2\le T`$, and gives $`R\le U`$. This rules out a product hit there. Summing dyadic exceptions proves (1).

## Determinants of reflected binary words

For $`N=sm`$ and $`j=N-1`$, let $`C_N(x)`$ denote the values of binary words $`W`$ with $`W(T)=T^jW(T^{-1})`$. At all multipliers of order greater than $`\sqrt p`$ on a density-one set of primes,

```math
  u,v,w,z\in C_N(x),\quad 2(uz-vw)=x^j
  \quad\Longrightarrow\quad
  \ln |A_m(x)|\ge \frac{Q}{2s\log_2 3}-O_s(Q/\ln Q).
```

For $`s=1`$ the exponent is $`0.31546\ldots`$. In proving this, the small-support range $`Y\le X^{1/(2s\log_2 3)}`$ already lies below $`T`$. The lift above has $`\ln R/m\le(\ln2)/(2\log_2 3)+o(1)<0.22`$. At $`M(P)=1.32`$ the right side of (2) exceeds $`0.26`$, so $`M(P)<1.32`$. For example the terms with $`|j|\le 1`$ already bound the numerator from below by $`1+2/e`$, and at $`v=1.32`$ the denominator is at most $`1+2e^{-v^2}/(1-e^{-3v^2})`$ which gives a quotient exceeding $`e^{0.24}`$. A cyclotomic factor is excluded since a primitive $`r`$th cyclotomic polynomial of degree at most $`m`$ has $`r\le 2m^2`$ by $`\varphi(r)\ge\sqrt{r/2}`$, and its roots modulo $`p`$ have order dividing $`r`$. Smyth's nonreciprocal lower bound exceeds $`1.32`$, so the unit $`\alpha`$ has a field involution taking it to $`\alpha^{-1}`$. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Write $`C=C_N(\alpha)`$. Every $`u\in C`$ satisfies $`\iota u=\alpha^{-j}u`$. The map $`(u,v)\mapsto u+\alpha v`$ is injective on $`C^2`$, as applying $`\alpha^j\iota`$ to a coincidence gives a second equality with $`\alpha^{-1}`$ in place of $`\alpha`$. Its range lies in $`2A_{N+1}(\alpha)`$. The face-count inequality for an image $`A`$ of a binary cube gives $`|2A|\le |A|^{\log_2 3}`$, and $`|A_{N+1}(\alpha)|\le 2R^s`$. Hence the number of native determinant values is at most $`|C|^4\le(2R^s)^{2\log_2 3}`$. For each $`D`$ among them the integer norm of $`2D-\alpha^j`$ is nonzero because $`\alpha^j`$ is a unit. Its logarithm is $`O_s(S\ln S)`$ by the same embedding estimate as for a product. The previous dyadic union bound, with $`U=X^{1/(2s\log_2 3)}\exp(-L_s S/\ln S)`$, proves the claim. [Face-count inequality and involution injection](when-one-palindromic-subset-sum-of-small-order-forces-binary-growth.md#counting-possible-palindromic-values-before-reduction)

## A family of misses of exactly the same multiplicative order

For positive integers $`a,b`$ and nonzero field elements satisfying $`z^b=x^a`$, one has the deterministic comparison

```math
           |A_m(z)|\le |A_m(x)|^{\,b\lceil a/b\rceil}.                 \tag{3}
```

Separate the positions at $`z`$ by residue modulo $`b`$. Within one nonempty class the sum is a scalar multiple of a binary sum in powers $`1,x^a,x^{2a},\ldots`$. Its largest exponent is at most $`a\lfloor(m-1)/b\rfloor <m\lceil a/b\rceil`$. Cutting the exponents into blocks of length $`m`$ therefore costs at most $`\lceil a/b\rceil`$ independent choices from $`A_m(x)`$ per class. There are at most $`b`$ classes. The same bound holds for negative $`a`$ with $`|a|`$ in the exponent, by reversing each progression and multiplying by a nonzero scalar.

Take only fractions $`1\le a\le b\le t`$ in lowest terms, with $`a,b`$ coprime to $`p-1`$. The equation $`z^b=x^a`$ has a unique solution of **exactly** the order of $`x`$. For a fixed $`x`$ of order greater than $`\sqrt p`$ and $`t\le Q`$, distinct fractions give distinct multipliers at all sufficiently large primes. Indeed a coincidence would imply that the order of $`x`$ divides the nonzero integer $`ab'-a'b`$, of absolute value at most $`t^2<\sqrt p`$. Formula (3) has exponent at most $`t`$ on this triangle. Combining it with (1), for

```math
                t\ln |A_m(x)|\le Q/(2s)-L_s Q/\ln Q                    \tag{4}
```

with a sufficiently large fixed $`L_s`$, **every** solution of $`z^b=x^a`$ with $`1\le a\le b\le t`$ misses $`1/2`$ from its two-word products at width $`sm`$. This follows from (3) without any coprimality assumption on the exponents. Replacing $`2s`$ in (4) by $`4s`$ gives misses for the four-word determinant at the same width by the earlier certificate. [Four-word determinant certificate](how-many-high-order-multipliers-must-miss-the-same-binary-determinant.md#one-half-target-hit-forces-large-ordinary-support-at-that-multiplier)

At **every** prime let $`M`$ be the order of $`x`$. For every integer $`t\ge3`$ with $`t^2<M`$, at least

```math
                            c\,\frac{t^2}{\ln t}                          \tag{5}
```

distinct $`z`$ of order exactly $`M`$ satisfy $`z^b=x^a`$ for some $`1\le a\le b\le t`$. This counts all solutions, including those with a common divisor in $`a,b`$. In the count allowing either order of $`a,b`$, writing $`z=x^j`$, the involution $`j\mapsto j^{-1}\bmod M`$ swaps the numerator and denominator. Restricting to $`a\le b`$ therefore keeps at least half. The proof combines reduced fractions with elements of prescribed additive order in the exponent group. The power of the logarithm in (5) is sharp. For every sufficiently large $`t`$ there are full prime-field multiplicative groups in which even the unrestricted count is $`O(t^2\ln\ln t/(\ln t\,\ln\ln\ln t))`$. [Exact-order count and upper example](how-many-multipliers-of-one-exact-order-share-a-short-power.md)

As a result the prime set of (1) already suffices for the following order-by-order estimate. Let $`E^\times_{s,M}(p)`$ denote the number of multipliers of order exactly $`M`$ missing the half product at width $`sm`$. For all sufficiently large primes in that set, all $`M>\sqrt p`$, and every $`x`$ of order $`M`$,

```math
  \ln |A_m(x)|\ \gg_s
      \ \frac{\ln p}{\sqrt{(1+E^\times_{s,M}(p))\,\ln(2+E^\times_{s,M}(p))}}. \tag{6}
```

Indeed set $`t=\lfloor Q/(3s\ln |A_m(x)|)\rfloor`$. If $`t<3`$ the desired bound is immediate. Otherwise $`t\le Q`$ and $`t^2<M`$ for large $`p`$, and all the multipliers in (5) miss by (4). Inverting $`t^2/\ln(2t)\ll E^\times_{s,M}(p)`$ proves (6). The same assertion holds with $`E^\times_{s,M}`$ replaced by the number of four-word determinant misses of that order, taking $`t=\lfloor Q/(5s\ln |A_m(x)|)\rfloor`$. The estimate (5) holds in any finite cyclic group. Its application to the fixed half uses the prime set in (1).

A stronger count holds on a density-one set of primes even when $`t`$ is chosen after seeing the mark. Fix any deterministic $`t_0=t_0(X)\to\infty`$ with $`t_0\le S`$. On a density-one set of primes, simultaneously for $`t_0\le t\le S`$, the number of distinct reduced fractions with both entries coprime to $`p-1`$ is

```math
              \gg \frac{t^2}{(\ln\ln(3t_0))^2}.                         \tag{7}
```

Set $`V=\sqrt{\ln t_0}`$, let $`W`$ be the product of primes through $`V`$, and put $`w=\varphi(W)/W\gg1/\ln(2V)`$. The elementary bound $`W\le V^V`$ gives $`W=t_0^{o(1)}`$. In each of $`[1,t/2]`$ and $`(t/2,t]`$ at least $`wt/2-O(W+1)`$ integers are coprime to $`W`$. For $`V<\ell\le S`$ prime, Brun–Titchmarsh bounds the proportion of dyadic primes $`p\equiv1\bmod\ell`$ by $`O(1/(\ell-1))`$. Hence the dyadic prime mean of the sum of $`1/\ell`$ over such divisors of $`p-1`$ is $`O(1/V)`$. After removing a proportion $`O(1/(Vw))=o(1)`$ of primes this sum is at most $`w/16`$. At any retained prime removing multiples of these divisors costs at most $`tw/16`$ in either interval. [Brun–Titchmarsh bound and the dyadic sieve](how-many-high-order-multipliers-must-miss-the-same-binary-determinant.md#counting-eligible-radical-degrees-at-the-same-prime)

For all integers $`b\le t`$ the mean of the sum of $`1/\ell`$ over prime divisors $`\ell>V`$ of $`b`$ is $`O(1/V)`$, since the count of multiples of $`\ell`$ is at most $`t/\ell`$. Thus only $`O(t/(Vw))=o(wt)`$ denominators have this sum above $`w/16`$. There remain $`\gg wt`$ denominators $`b>t/2`$ in the second interval coprime to both $`W`$ and $`p-1`$ with sum at most $`w/16`$. For each, requiring $`(a,b)=1`$ discards at most another $`tw/16`$ candidates from the first interval, leaving $`\gg wt`$ choices of $`a`$. This proves (7). The sieve discards the same primes for all $`t`$ in the specified range.

In particular if $`\ln |A_m(x)|/Q`$ is small at one high-order multiplier, the order class containing that multiplier must already contain a whole set of misses, quantified by (4), (5) and (7). A sufficient condition for Lehmer is that there exist fixed $`s,t`$ for which, on a density-one set of primes, **every** high-order $`x`$ has even one solution $`z^b=x^a`$, $`1\le a,b\le t`$, with $`1/2\in A_{sm}(z)A_{sm}(z)`$. No restriction on the order of $`z`$ is needed for this implication. Equations (1) and (3) give a fixed positive lower bound on $`\ln |A_m(x)|/Q`$, which gives the high-order subset-sum criterion. The existence of the product at such a bounded fraction remains open. [High-order finite-field criterion](how-many-high-order-multipliers-must-miss-the-same-binary-determinant.md#the-finite-criterion) · [Published finite-field formulations, Theorems 3 and 4](https://arxiv.org/html/1810.13363)
