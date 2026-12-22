# A two-radius test at an arbitrarily slowly growing position

Fix **any** integer function $j=j(n)\to\infty$ with $j\le n/2$. It can grow arbitrarily slowly. Take an $n$-bit prime $p$ and a multiplier $x$ of order greater than $p^{1/3}$. In the following test the translation is the difference of two adjacent powers,

~~~math
                            y=x^j(1-x).
~~~

For $`0\le k<n`$, choose a uniform $k$-set $A$ of exponents from $1,\ldots,n-1$. Let $`c_A(u)`$ count its subsets with sum $u$ of the corresponding powers modulo $p$. Define

~~~math
     a_k(y)=2^{-k}\mathbb E_A\sum_{u\bmod p}\min(c_A(u),c_A(u-y)),
     \qquad C_y(z)=(1-z)\sum_{k=0}^{n-1}a_k(y)z^k .
~~~

## One finite inequality

Uniform exponential growth of ordinary binary sums is equivalent to the following assertion. For some $\eta>0$, all sufficiently large inputs above and all $`0<z<1`$,

~~~math
             \boxed{\displaystyle C_y(z)-C_y(z^2)\le 1/4-\eta.}       \tag{1}
~~~

The same equivalence holds with $y=x^j$ alone. There is no scale parameter to estimate before testing the polynomial, and the upper bound $1/4$ with no saving holds for every list.

For the adjacent difference one can instead test **every fixed integer** $j\ge0$, with $\eta$ independent of $j$ and the cutoff on $n$ allowed to depend on $j$. The same fixed-index formulation works for the single power. In the case of the [dominant positive real conjugate](two-adjacent-powers-at-the-critical-sample-size.md#two-translations-on-the-same-mask), (1) just for $y=1-x$ would already exclude such a sequence of small units. This last assertion is restricted to that class.

## Exact Abel error and its Tauberian converse

The coefficients are expected overlaps of the conditional subset-sum laws with their translates. Adding a site can only increase overlap since convolution contracts total variation. Thus for $y\ne0$ we can take a random variable $`T\in\{1,\ldots,n\}`$ with $`\Pr(T\le k)=a_k(y)`$ for $`k<n`$. The remaining probability is placed at $n$. By summing the geometric series,

~~~math
 \begin{aligned}
         C_y(z)&=\mathbb E z^T-z^n,
    \\ \frac14-C_y(z)+C_y(z^2)
           &=\mathbb E(z^T-1/2)^2+z^n(1-z^n).
 \end{aligned} \tag{2}
~~~

At $`0<\delta<1/4`$, if the error in (2) is at most $\delta$, then $z^n\le1/2+\sqrt\delta$ since $z^n\le\mathbb E z^T$. In particular $z^n\le4\delta$ for $\delta\le1/16$. Set $L=\ln2/\ln(1/z)$. For $`0<\lambda<1`$ we have

~~~math
    \Pr(|T/L-1|\ge\lambda)
             \le \frac{4\delta}{(1-2^{-\lambda})^2}.                 \tag{3}
~~~

This follows by inverting the exponential on both sides of $1/2$. Hence near equality implies $L=o(n)$ and $T/L\to1$ in probability. Conversely these two properties suffice for near equality. In fact for every $u>0$ they give

~~~math
                 C_y(e^{-u/L})\longrightarrow e^{-u}.                \tag{4}
~~~

Thus the difference at just two radii detects a jump of the individual coefficients. The censoring term in (2) automatically removes the range $L\asymp n$.

## Why uniform growth gives a margin

Let $r$ be the largest number of positions among $0,\ldots,n-1$ with distinct subset sums. The [bound from shattering](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#the-late-tail) is $S\le r\ln(en/r)$ for the log number $S$ of full binary sums. Under uniform growth this implies $r\gg n$, since the order hypothesis implies order at least $n$ eventually.

For **any** prescribed $y\ne0$, the [early overlap bound (4)](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#any-nonzero-translation) gives $`a_k(y)\ll k/r`$ for all $k\ge1$. Indeed retain the $n-1$ sites independently at $q=\min(1,4k/(n-1))$. The size is at least $k$ with probability bounded below by an absolute constant, by the second moment or deterministically when $q=1$. Use monotonicity and the bound $(2n-1)q/r$ for this random size.

If the margin failed then (2) and (3) would force $`a_{\lceil 2L\rceil}(y)\to1`$ at $L=o(n)$, contradicting the early bound. Quantitatively, for $r$ sufficiently large the error in (2) is at least $\exp(-Cn/r)$ with an absolute $C$. Indeed if the error is smaller than a sufficiently small constant then $`a_{\lceil 2L\rceil}(y)\ge1/2`$ whenever $`\lceil 2L\rceil<n`$, so $L\gg r$. This also holds if $\lceil 2L\rceil\ge n$. Now use $z^n=2^{-n/L}\le4\delta$.

## Moving the test towards the start

If uniform growth fails, take [nontorsion units with arbitrarily small positive log Mahler measure](../2026-12-21/the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#the-two-directions-of-the-abel-test) $H\to0$. For each such unit $\beta$ of degree $d$, take [arbitrarily large reducing primes of order greater than the cube root](../2026-12-21/the-degree-and-measure-forced-by-one-large-sampling-probability.md#reductions-with-growing-degree), writing $x$ for the reduction. Choose the bit lengths so large that

~~~math
       d\ln(6n)=o(nH),\qquad
       d\ln(6j)=o(jH),\qquad j=j(n)\longrightarrow\infty .
~~~

This is possible whatever the speed of divergence of $j(n)$. For the version with separate cutoffs for each fixed integer, first choose a sufficiently large integer $j$ for the current unit, then choose $n$ exceeding its cutoff and $2j$. The same estimates hold along the resulting sequence.

Put $L=nH/\ln2$. For $`k/L\to v<1`$, the [subcritical estimate (1)](../2026-12-21/overlap-at-every-prescribed-translation-below-the-mask-threshold.md#uniformity-in-a-fixed-translation) at the unit gives $`a_k(y)\to0`$. Use the full interval, since excluding the first site changes this probability experiment by at most $k/n=o(1)$. The comparison transfers exactly to the prime. A nonzero difference of binary sums, even with the extra translation, has log absolute norm at most $`d\ln(3n)+nH<\ln p`$. Such an integer norm cannot be divisible by $p$.

For $`1<v<\infty`$ take $`1<v'<v`$ and independent retention probability $q=v'H/\ln2$. With probability tending to one the total retained on $1,\ldots,n-1$ is at most $k$. It suffices by monotonicity to obtain expected overlap tending to one with this sampling scheme. We will use only the first $2j-1$ eligible sites.

For $l$ comparable to $j$ let $`F_l(q)`$ be the mean Shannon entropy given the sites of the binary sum at $\beta$ on an interval of $l$ sites, independently retained at rate $q$. At the chosen rate and at each fixed intermediate rate $q'=v''H/\ln2$ with $`1<v''<v'`$, we have

~~~math
                    F_l(q),\ F_l(q')=lH+o(lH)                        \tag{5}
~~~

in the sense that each has this estimate. Indeed condition on the binomial sample size and use the [largest mass bound (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) on this interval. The lower bound on negative log peak applies with probability tending to one. The upper bound is the log support estimate $lH+O(d\ln(6l))$ by packing the conjugate coordinates as in the [box argument](two-adjacent-powers-at-the-critical-sample-size.md#how-the-finite-experiment-recovers-the-limit).

Differentiate the finite expectation in retention probability. Its derivative is the sum, over the $l$ positions, of the mean information about a fresh fair bit at that site with the others sampled independently. Each information is nonnegative and decreasing with retention probability by adding independent noise. Thus

~~~math
                0\le F_l'(q)\le
                 \frac{F_l(q)-F_l(q')}{q-q'}=o(l).
~~~

Take $l=j-1$. For the target $j$, place an interval of length $l$ within $[1,2j-1]$ so that the target occurs at any given one of its $l$ offsets. The same is possible for target $j+1$. A common shift of all powers is invertible, so the estimates depend only on the offset. For each target the information in the larger interval with that site forced is bounded above by **each** of the shorter interval informations, and hence by their average $o(1)$. Pinsker for the two output laws and their mixture bounds the mean squared total variation at the corresponding step by twice this information. Including the target itself if sampled only decreases the distance. Both translations $x^j$ and $x^{j+1}$ therefore have expected distance $o(1)$ on this mask. So does their difference by the triangle inequality.

Consequently $`a_k(y)\to1`$ for every fixed $v>1$ with $k/L\to v$. Since $nH\to\infty$ and $H\to0$, these two coefficient limits give $T/L\to1$ with $L=o(n)$. Equations (2)–(4) now contradict (1). This proves the equivalences. For a positive real contraction accounting for asymptotically all of $H$, the [adjacent-power theorem (1)](two-adjacent-powers-at-the-critical-sample-size.md#two-translations-on-the-same-mask) gives the same two coefficient limits with $j=0$ for the difference.

This leaves a strict inequality at a pair of radii. A bound for each fixed position with a saving tending to zero with the position would still allow the general obstruction.
