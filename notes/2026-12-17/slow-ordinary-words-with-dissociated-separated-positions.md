# Slow ordinary words with dissociated separated positions

Let $`n=\lceil\log_2p\rceil`$ at an odd prime. Write $`Y_m(x)`$ for the number of distinct sums of subsets of $`1,x,\ldots,x^{m-1}`$ in $`\mathbb F_p`$. Let $`C_m(x)`$ be the probability of equal endpoints of two independent uniform binary words of length $`m`$. A set of positions is dissociated when all its subsets have different sums. The original question asks for $`Y_n(x)\ge e^{cn}`$ with absolute $`c>0`$ for every sufficiently large prime and every multiplier of order at least $`n`$.

Fix **any** positive integer function $`L(n)\to\infty`$ and any nonnegative real function $`\eta(p)\to0`$. It suffices to test the original assertion at multipliers of order above $`p^{1/2+\eta(p)}`$ satisfying all the following conditions. Put $`X=2^{n-1}`$.

1. Every subset of the original positions with consecutive occupied indices at distance at least $`L(n)`$ is dissociated.
2. At every integer stride $`L(n)\le k\le p-1`$, every progression of $`w_k`$ powers with this stride is dissociated, with arbitrary starting exponent and
   ~~~math
   w_k=\max\{0,\lfloor \log_3(X/(k^2n^4))\rfloor\}.
   ~~~
3. At the **full** binary width the same strides satisfy
   ~~~math
   \sum_{L(n)\le k\le p-1}\frac{C_n(x^k)-2^{-n}}{k^2}
     \le \frac{n^3}{X}.
   ~~~

For example, simultaneously through any cap $`k\le p^{\theta+o(1)}`$ with fixed $`0\le\theta<1/2`$, condition 2 gives at least $`((1-2\theta)\ln2/\ln3-o(1))n`$ independent binary positions per tested stride. Condition 3 gives $`Y_n(x^k)\ge p^{1-2\theta-o(1)}`$ individually there, by the collision inequality $`Y_n\ge1/C_n`$. Separated positions in the original word can be highly irregular.

More precisely, on failure of the original assertion, **each proposed exponent** $`c>0`$ is violated on a set of primes of positive natural density satisfying all three restrictions and the stated order bound. The restricted assertion may therefore be tested on any density-one set of primes, or on any prescribed unbounded sequence of dyadic widths with a vanishing fraction of its primes discarded at each width. The exponential lower bound for the original word at these inputs remains open.

## A fixed unit and every separated mask

Let $`\alpha`$ be any fixed nontorsion algebraic unit of degree $`d`$, log Mahler measure $`H<\ln2`$ and house $`R=\max_\sigma|\sigma(\alpha)|>1`$. Set $`k_0=\lceil\ln2/\ln R\rceil`$. For a conjugate of modulus $`R`$, in any nonzero signed sum of powers at exponents with successive gaps at least $`k_0`$, the term of greatest exponent strictly dominates all the preceding ones in absolute value. Indeed the sum of their relative moduli is at most a *finite* partial sum of $`\sum_{j\ge1}2^{-j}`$. This proves dissociation at $`\alpha`$ for every such mask, without a span restriction. In particular the powers of $`\alpha^k`$ have distinct binary sums at every width for all $`k\ge k_0`$.

For a root $`x`$ of the minimal polynomial of $`\alpha`$ modulo $`p`$, reduction at $`x`$ defines a homomorphism from $`\mathbb Z[\alpha]`$. For any nonzero signed polynomial $`F`$ of degree below $`m`$ and any integer $`k\ge1`$, a nonzero $`F(\alpha^k)`$ satisfies

~~~math
 \ln|N_{\mathbb Q(\alpha)/\mathbb Q} F(\alpha^k)|
 \le d\ln m + k(m-1)H.
~~~

This follows by multiplying the bounds at the conjugates. If $`F(x^k)=0`$, the nonzero norm is divisible by $`p`$, as seen from the resultant. At $`m=n,k=1`$ the right side is less than $`\ln p`$ eventually. Thus at **every** sufficiently large prime admitting a root, the equality partition of original words is exactly the one at $`\alpha`$, simultaneously for all reduction roots. Condition 1 holds already with gap $`k_0`$. Also the order of each $`x`$ exceeds $`n`$ eventually, since the nonzero norms of $`\alpha^r-1`$ for $`1\le r\le n`$ have logarithm at most $`d\ln2+nH<\ln p`$.

The original support is at most $`(O(n))^d e^{(n-1)H}`$. Indeed, in each real embedding coordinate and each of the two real coordinates of every complex place, the native endpoints have modulus at most $`n\max(1,|\sigma(\alpha)|^{n-1})`$. Use cubes of side $`1/3`$ in these $`d`$ real coordinates. Two distinct endpoints within one cube would have a nonzero integral difference of absolute norm below one. Counting the cubes gives the claim. By submultiplicativity of $`Y_m(\alpha)`$, the original log support per position has a limit $`\lambda(\alpha)\le H`$. [Earlier fixed-unit support estimate and a construction with growing radical degree](../2026-12-16/ordinary-word-fibers-with-dissociated-binary-digit-lists-at-every-stride.md)

## Simultaneous exact widths beyond the original word

In the dyad $`X<p<2X`$, fix $`k_0\le k\le 2X`$ with $`w_k\ge1`$. Every nonzero signed polynomial of degree below $`w_k`$ is nonzero at $`\alpha^k`$ by leading-term dominance. There are fewer than $`3^{w_k}`$ such polynomials. Each norm excludes at most $`(d\ln w_k+k(w_k-1)H)/\ln X\ll_\alpha k`$ primes, since $`w_k\le n`$. Summing over $`k`$, the number of exceptional primes is at most

~~~math
 O_\alpha\left(\sum_{k\le2X} \frac{X}{k^2 n^4}\,k\right)
       =O_\alpha(X/n^3).
~~~

Every remaining prime admitting a root satisfies condition 2 at all roots, already from $`k_0`$. A change of starting exponent scales every output by the same nonzero factor.

For condition 3, write $`u_n(z)=C_n(z)-2^{-n}`$. This counts collisions between different words. For each fixed $`k\ge k_0`$ take a pair of independent fair words of length $`n`$. Distinct words give a nonzero difference polynomial $`F`$ with $`F(\alpha^k)\ne0`$. Every prime where this pair collides at *any* reduction root divides its absolute norm. Summing this event over all primes in the dyad and averaging over the pair gives

~~~math
 \sum_{X\lt p<2X}\max_x u_n(x^k)
       \le \frac{d\ln n + k(n-1)H}{\ln X}
       \ll_\alpha k .
~~~

Here the maximum runs over the reduction roots at $`p`$, with value zero for an empty set. It is bounded by the probability of a collision at one or more roots. Multiplying by $`k^{-2}`$ and summing through $`2X`$ bounds the total by $`O_\alpha(n)`$. At most $`O_\alpha(X/n^2)`$ primes can exceed the condition 3 threshold, even summing the maxima over all $`k\ge k_0`$ through $`2X`$. The remaining primes satisfy the condition at every root. In the analogous estimate for arbitrary multipliers the threshold stride and the bound depend on the collision probability at the original multiplier. Here a fixed source gives the estimate from the single stride $`k_0`$ onwards. [Weighted collision estimate for arbitrary multipliers](../2026-12-09/how-quickly-the-powers-of-an-arbitrary-slow-generator-recover-binary-growth.md)

## High order at the same primes

If there is no uniform positive exponent in the original problem, the all-prime inverse theorem supplies fixed nontorsion units of arbitrarily small log Mahler measure. Given $`c>0`$ take one with $`H<\min(c,1/5)`$. Its original rate is at most $`H+o(1)`$ at every reduction root. For all sufficiently large $`n`$, $`L(n)\ge k_0`$, so growing $`L`$ imposes all three stated conditions at the primes retained above. [Inverse estimate from the largest binary fiber](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

The primes splitting completely in the fixed normal closure of $`\mathbb Q(\alpha)`$ have positive natural density by Chebotarev, hence positive relative proportion in every sufficiently large dyad. The exceptional counts above remove a vanishing proportion. Intersect also with the density-one set on which every multiplier of order from $`n`$ through $`p^{1/2+\eta(p)}`$ satisfies $`Y_n\ge e^{n/5}`$. The original rate and the elementary lower bound on order exclude this entire range at every reduction root. The retained split primes therefore give the claimed violation in each sufficiently large dyad, and their union has the original positive density. [Sharp square-root order theorem](the-sharp-binary-prefix-rate-through-square-root-order.md) · [Chebotarev density theorem](https://math.uni.lu/wiese/notes/GalRep.pdf#page=11)

There is an unconditional example. At Lehmer's degree-ten Salem number $`\tau=1.1762808\ldots`$, one has $`H=\ln\tau<0.163`$ and $`k_0=5`$. At a positive density of primes, the full binary word has at most $`\exp((\ln\tau+o(1))n)`$ outputs although every mask with consecutive gaps at least five is dissociated and every stride from five onwards satisfies conditions 2 and 3. Thus near-maximal full-width counts at all these powers are compatible with an original support exponent below 0.163. [Smyth, *Seventy years of Salem numbers*, §2](https://webhomes.maths.ed.ac.uk/~chris/papers/Salem_survey270814.pdf#page=5)
