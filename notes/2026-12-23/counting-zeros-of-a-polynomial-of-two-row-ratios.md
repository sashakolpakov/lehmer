# Counting zeros of a polynomial of two-row ratios

One finite word length and an Abel average of all lengths give the same limiting count of zeros. It is the **number of integers** $Q\ge2$ strictly below a threshold determined by the infimum of the log measures. We give an unconditional upper bound growing as a power of a double logarithm of the disk radius. A bounded subsequence would suffice for uniform exponential growth.

## Finite coefficients and two choices of averaging

At each pair of integers $m\ge1$, $Q\ge2$ use primes of bit length $2Qm$ and multipliers $x$ with $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. Write

~~~math
       B=\sum_{j=0}^{m-1}\{0,x^{Qj}\},\qquad S=\ln|B|,
       \qquad T=\ln(|B+xB|/|B|).
~~~

Let $`b_{m,Q}`$ be the maximum of $`|B|/|B+xB|`$ over these inputs with

~~~math
                        m/200\le S\lt m/100.                            \tag{1}
~~~

Use zero for an empty maximum. The **strict** upper bound will settle the boundary case in the proof. These are rational coefficients from finite counts.

For integer $L\ge2$ form the polynomial

~~~math
       F_L(z)=1+\sum_{Q=2}^L b_Q z^{Q-1}.
~~~

Use any probability weights on the positive word lengths and take $`b_Q`$ to be the corresponding weighted mean of $`b_{m,Q}`$. Require only that the total weight below $L^3$ is at most $2^{-3L^2}$ for all sufficiently large $L$. Examples include

* the single word length $m=L^3$,
* the ordinary Abel average $`b_Q=(1-r)\sum_{m\ge1}r^{m-1} b_{m,Q}`$ for $r=1-2^{-L^3}$.

The estimates are uniform over the allowed weights. The first choice uses only finite polynomials of rational numbers.

## A zero count with an integer limit

Let $`N_L`$ count the complex zeros of $`F_L`$ in $`|z|<2^L`$, with multiplicity, and let $`H_*`$ denote the infimum of log Mahler measures of nontorsion algebraic units. Then

~~~math
 \boxed{\displaystyle
         \lim_{L\to\infty} N_L
              =\#\{Q\in\mathbb Z:Q\ge2,\ QH_*<1/100\}.}             \tag{2}
~~~

An infinite limit means divergence along **all** $L$. In the finite case the count is eventually constant. Unconditionally,

~~~math
       \boxed{\displaystyle
           N_L\le(1/225+o(1))
                     \left(\frac{\ln L}{\ln\ln L}\right)^3 .}         \tag{3}
~~~

In particular, if $`N_L\le K`$ for infinitely many $L$ with an integer $K\ge0$, then $`H_*\ge 1/(100(K+2))`$. Thus a bounded subsequence, even for just one choice of the weights, is equivalent to [uniform exponential growth of ordinary binary sums](../2026-12-21/one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#an-excess-at-one-common-width), using also [the fixed-unit construction](../2026-12-21/one-dilate-of-the-binary-sums-on-a-single-row.md#what-failure-would-produce). Whether the right side of (2) is finite remains open.

There is a test with **no complex zeros to compute**. Take the single length $L^3$. Uniform exponential growth is equivalent to the existence of a fixed $C$ such that at infinitely many $L$,

~~~math
       |F_L(-2^j)|\le 2^{Cj}
         \quad\text{for at least }\lceil\ln^3 L\rceil
                  \text{ different integers }L\le j\le 2L.           \tag{4}
~~~

When growth holds, one $C$ works at all these points for all large $L$. Under failure the same number of small values is impossible even with arbitrary phases chosen separately for every term at every test point.

## What happens at an individual stride

For each fixed $Q$ with $`QH_*<1/100`$ we have $`b_{m,Q}\gg_Q1`$ for all sufficiently large $m$. Indeed take a nontorsion unit $\alpha$ of least degree $d$ with $`QH<1/100`$, $H=\ln M(\alpha)$. Every positive power has the same degree, by [taking a relative norm](../2026-12-21/one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#an-excess-at-one-common-width). Choose the least integer $k\ge1$ with $kQH\ge1/200$. Then $v=kQH\in[1/200,1/100)$, by minimality if $k>1$ and the initial choice of $\alpha$ otherwise.

Use $\gamma=\alpha^k$ as multiplier and $\theta=\gamma^Q$. The [uniform count for neutral conjugates](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) gives for the whole block at $\gamma$ and one row at $\theta$ respectively

~~~math
   \ln |A_{Qm}(\gamma)|=mv+\nu\ln(Qm)+O_d(1),\qquad
   \ln |A_m(\theta)|=mv+\nu\ln m+O_d(1)
~~~

with the same neutral count $\nu$. The [all-width volume bound](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives $`\ln |A_m(\theta)|\ge mv`$, also at the lower endpoint. As in the [single-row reduction](../2026-12-21/one-dilate-of-the-binary-sums-on-a-single-row.md#what-failure-would-produce), for every sufficiently large $m$ there is a prime of the specified length admitting an eligible reduction of $\gamma$. The entire partition survives since $`mv+d\ln(Qm)<\ln p`$. Both adjacent rows together lie in the whole block, proving the assertion.

In the other direction, **uniformly** over all $Q$ with $`QH_*\ge1/100`$, for all sufficiently large $m$,

~~~math
                   b_{m,Q}\le \exp(-c m/\ln(2m)) .                  \tag{5}
~~~

Otherwise some input satisfying (1) has $`T<c m/\ln(2m)`$. Then $`T<S`$ and $`\kappa=\ln(|B+B|/|B|)\le2T`$. Take $c$ sufficiently small. The [one-collision case of the two-row lift (4)](two-adjacent-binary-rows-at-arbitrary-stride.md#when-a-collision-forces-a-common-number-field) gives a nontorsion unit $\alpha$ with $\theta=\alpha^Q$ of the same degree. The entire partition lifts and $`\ln M(\theta)=Q\ln M(\alpha)\le(S+53\kappa)/m<1/50`$. Apply the [binary volume estimate (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) at $\theta$ to get $`mQH_*\le S`$, contrary to (1). This proves (5) including equality at the threshold. In particular the contributions of these strides at $`|z|\le 2^{2L}`$ sum to $o(1)$, since the small word lengths contribute at most $L2^{2L^2}2^{-3L^2}$ and the others at most $L2^{2L^2}\exp(-cL^3/\ln(2L^3))$.

If $`H_*>0`$, the surviving strides form a fixed finite initial interval, possibly empty. The last term of this interval, or the constant term for the empty interval, dominates all others in absolute value combined on $`2^L\le|z|\le2^{2L}`$. Indeed its coefficient is bounded below and all coefficients are at most one. The degree of that term is exactly the size of the interval. Rouché's theorem gives (2) in this case, and (4) follows as well.

## How many terms can contribute

Fix $\eta>0$ and put $K=(1/225+\eta)(\ln L/\ln\ln L)^3$. For $K\le Q\le L$ and $m\ge L^3$, the [stride estimate (2) and its improvement](two-adjacent-binary-rows-at-arbitrary-stride.md#lower-bounds-in-the-prime-cycle) use $V=Qm/S\in(100Q,200Q]$ and give

~~~math
        T\ge \min\left\{\frac{c L^3}{\ln\ln(200L)}, E(100Q)\right\},
      \qquad
       E(v)=\exp\left((v/12)^{1/3}
                  \big(\ln v+\tfrac32\ln\ln v-C\big)\right).
~~~

Here $E$ is eventually increasing and

~~~math
                \ln E(100K)
                   =\big((1+225\eta)^{1/3}+o(1)\big)\ln L.
~~~

Since $E(100Q)/Q$ is also eventually increasing, $E(100Q)\ge 4LQ$ throughout this range for large $L$. The other term exceeds $4LQ$ as well. This proves, uniformly on $`|z|\le2^{2L}`$,

~~~math
                    \sum_{K\le Q\le L} Q b_Q |z|^{Q-1}=o(1),        \tag{6}
~~~

again allowing for the total weight of small lengths. The constant $1/225$ comes from $3^3\cdot100/12=225$.

## A dominant term at almost every radius

At integer $j$ give the exponent $a$ of each term probability proportional to its value at $2^j$, including the constant. Write $`\pi_{j,a}`$ for these probabilities and $`\mu_j`$ for their mean exponent. By (6), $`\mu_{2L}\le K+o(1)`$. Directly from the tilt by $2^a$,

~~~math
 \begin{aligned}
      \mu_{j+1}-\mu_j
        &=\sum_{a>b}(a-b)(1-2^{b-a})\pi_{j+1,a}\pi_{j,b}
        \\ &\ge \tfrac14\left(1-\sum_a\pi_{j,a}^2\right)
         \ge \tfrac14(1-\max_a\pi_{j,a}).
 \end{aligned}                                                       \tag{7}
~~~

Indeed the tilted law gives at least the old probability to every upper interval, by comparing the average weight on it and on its complement. Thus the probability that an independent tilted draw exceeds an old draw is at least the probability of strict increase between two independent old draws. The latter is half the probability of inequality.

Summing (7), at most $16K+o(1)$ indices $`\lceil L/2\rceil\le j<2L`$ have largest mass below $3/4$. At every other index a single term dominates on the entire circle. Rouché's theorem gives exactly its exponent as the number of zeros in $`|z|<2^j`$. Also the modulus of the sum, even after independent phase changes, is at least $`F_L(2^j)/2`$.

By (6) the dominant exponent is less than $K$. Taking such a circle with $`L\le j<2L`$ proves (3) on letting $\eta$ decrease to zero. If $`H_*=0`$, for each fixed $a\ge1$ the coefficient $`b_{a+1}`$ is bounded away from zero for large $L$. Thus the sum of the masses below $a$ tends to zero uniformly for $j\ge L/2$. Choose a dominant circle with $`L/2\le j<L`$. Its exponent is at least $a$, so $`N_L\ge a`$. This proves (2) under failure. Finally, taking $a>C$ in the same lower bound gives $`F_L(2^j)/2>2^{Cj}`$ on $[L,2L]$ for all large $L$. Since $16K+1+o(1)=o(\ln^3 L)$, this proves the converse in (4).
