# The first drop when one random power is replaced by one

## A comparison of integer counts

Let $p$ be an odd $n$-bit prime and let $x$ have order at least $n$. Take $m=2n-1$ possible exponents

~~~math
                   J=\{1-n,\ldots,-1,0,1,\ldots,n-1\}.
~~~

For $v\in\mathbb F_p$ let $C_k(v)$ count the ordered lists of $k$ exponents from $J$ whose powers sum to $v$, allowing repetitions. Set $C_0(0)=1$ and the other empty counts to zero. Define

~~~math
      \Delta_k=\frac1{2m^k}\sum_v|C_k(v)-m C_{k-1}(v-1)|,\qquad
      K=\min\big(\{n\}\cup\{1\le k\le n:\Delta_k\le1/2\}\big).
~~~

This is the total variation distance between the ordinary sum of $k$ independent random powers and the same experiment with one slot forced to be $1$. The distance is nonincreasing in $k$ since both laws acquire the same independent summand. In graph terms the two distributions start from a random neighbor of zero and the particular neighbor one, then take $k-1$ steps with the same directed edges and multiplicities.

There is also a prediction interpretation. For the random $k$-step sum $V$, let $N_0$ count the slots whose chosen exponent is zero. Counting lists with one marked slot gives

~~~math
       \Delta_k=\frac12\mathbb E
                  \left|\frac{m}{k}\mathbb E[N_0\mid V]-1\right|.
~~~

In fact the density of the forced sum relative to the original one at $v$ is $m C_{k-1}(v-1)/C_k(v)$ wherever the denominator is positive. The support inclusion holds since zero is an allowed exponent. With equal prior probabilities the best success probability for telling which experiment produced the sum is $(1+\Delta_k)/2$.

Write $Y$ for the number of distinct ordinary binary sums on $1,x,\ldots,x^{n-1}$, and $d$ for the largest number of these positions on which all binary sums are distinct. The following bounds hold for **every** $1\le k\le n$,

~~~math
 \boxed{\begin{aligned}
       k\Delta_k^2 &\le 256\ln Y,
      \\ d(1-\Delta_k)\ln2
             &\le \frac{216}{5}\, k\ln\big(e(1+n/(2k))\big).
 \end{aligned}}                                                      \tag{1}
~~~

In particular, with absolute constants,

~~~math
       \boxed{\displaystyle
               K\ll\ln Y\ll K\ln^2(en/K).}                           \tag{2}
~~~

Indeed use the first inequality just before $K$, with $\ln Y\ge\ln(n+1)$ handling $K=1$. If $K<n$, use the second at $K$ and the [counting bound](one-unit-translation-of-a-biased-binary-sum-around-the-middle.md#adding-digits-to-one-common-random-sum) $\ln Y\le d\ln(en/d)$. For $d\le K$ use monotonicity of $u\ln(en/u)$ up to $n$, otherwise bound the logarithm by $\ln(en/K)$. If $K=n$ use $Y\le2^n$.

**Remaining problem.** Find a fixed $0<c<1$ such that for $k=\lfloor cn\rfloor$ at every sufficiently large eligible input,

~~~math
            \sum_v\min\{C_k(v),m C_{k-1}(v-1)\}\lt m^k/2.               \tag{3}
~~~

By (2) this is equivalent to uniform exponential growth. In fact (1) gives growth rate at least $c/1024$ in the lower limit from (3). Conversely a uniform positive growth rate forces $\Delta_k\to1$ uniformly as $k/n\to0$, since $d/n$ is then bounded below. The argument yields an unconditional lower bound on the distance in terms of $d$, leaving (3) open.

## Passing to independent counts and back

Write $\mu_l(v)=m^{-l}C_l(v)$. Give each exponent in $J$ an independent Poisson count of mean $a$. Let $P$ be the law of the sum together with the total count, in $\mathbb F_p\times\mathbb Z$. If $p_l$ denotes the Poisson mass of mean $ma$, the slice at count $l$ is $p_l\mu_l$. Put

~~~math
        \delta(a)=\|P-\tau_{(1,1)}P\|_{\rm TV},
~~~

with $\tau$ denoting translation. We need just two comparisons,

~~~math
      \boxed{\displaystyle
         \delta(k/(2m))\ge\Delta_k/4,\qquad
         1-\delta(4k/m)\ge(5/36)(1-\Delta_k).}                        \tag{4}
~~~

For the first compare the slices $p_l\mu_l$ and $p_{l-1}\tau_1\mu_{l-1}$. Changing the first weight to $p_{l-1}$ costs in total at most $\delta(a)$ in half the sum of absolute values since the count marginal has distance at most $\delta(a)$ from its translate. Thus

~~~math
       2\delta(a)\ge\sum_{l\ge1}p_{l-1}\Delta_l
             \ge\Delta_k\Pr\{\mathrm{Poisson}(ma)\le k-1\}.
~~~

At mean $k/2$ the last probability is at least $1/2$ by Markov. For the other comparison sum the common masses, keeping $l\ge k$. These contribute at least

~~~math
        (1-\Delta_k)\sum_{l\ge k}\min(p_l,p_{l-1}).
~~~

At mean $4k$ we have $p_{l-1}/p_l=l/(4k)\ge1/4$ there. Chebyshev gives mass at least $1-4/(9k)\ge5/9$ to $l\ge k$. This proves (4). Keeping the count coordinate makes it possible to compare the two adjacent lengths directly.

## A large distance forces large ordinary support

Use $a=k/(2m)\le1/2$. On the original $n$ positions take independent Poisson counts of this mean. Write $g_i=(x^i,1)$. Let $D_i$ be the distance between the law of the sum of count times $g_j$ over $j\ne i$ and that law translated by $g_i$. Scaling the first coordinate by $x^{-i}$ and adding independent terms to complete $J$ gives

~~~math
                           D_i\ge\delta(a).
~~~

At each site generate a flag of probability $2ae^{-a}$. On flagged sites use a fair bit for the count. Otherwise use the residual count law. This is possible since the Poisson masses at zero and one are at least $ae^{-a}$. Reveal the flags and all unflagged counts. Conditional on this information the sum and total count together have entropy at most $\ln Y+\ln(n+1)$, since only ordinary binary choices remain.

At any fixed revelation, the sum of the mutual informations between each remaining bit and the output is at most that entropy by independence. For a flagged site $i$ the information is at least half the square of the conditional distance of the two output laws, by Pinsker's inequality. Averaging over the revelations conditional on $i$ being flagged, the mean distance is at least $D_i$ by convexity and independence of the other counts. Hence

~~~math
      2\ln Y\ge\ln Y+\ln(n+1)
          \ge ae^{-a}\sum_i D_i^2\ge k\Delta_k^2/128,
~~~

using distinctness of the powers, (4), $na\ge k/4$ and $e^{-a}\ge1/2$. This proves the first bound in (1).

## An overlap limits the number of independent positions

Now take $a=4k/m$ and use independent Poisson counts on the extended interval $[1-n,2n-2]$. Write $Z$ for their sum with labels $g_j$. For every $0\le i<n$ the interval contains $i+J$, so by scaling and independent addition,

~~~math
          \|\mathcal L(Z)-\mathcal L(Z+g_i)\|_{\rm TV}\le\delta(a).
~~~

The entropy of one count is at most $(1+a)\ln(1+a)-a\ln a$ by comparison with the geometric distribution of the same mean. Thus

~~~math
          \mathsf H(Z)\le(3n-2)a\big(1+\ln(1+1/a)\big)
                          \le 6k\ln\big(e(1+n/(2k))\big).
~~~

Add independent fair bits on $d$ positions having distinct ordinary subset sums. As in the [single-bit comparison](one-unit-translation-of-a-biased-binary-sum-around-the-middle.md#adding-digits-to-one-common-random-sum), each increases entropy by at most $\delta(a)\ln2$ using the common part of the two translated laws. Conditioning on $Z$ shows the final entropy is at least $d\ln2$. Therefore

~~~math
       (5/36)(1-\Delta_k)d\ln2
               \le (1-\delta(a))d\ln2\le\mathsf H(Z),
~~~

as required. This completes the proof using only finite count comparisons and elementary probability.

The [uniform dissociation estimate (2)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle) also gives, with $`r=\mathop{\mathrm{ord}}_p(x)`$ and $`g=\max\{(\ln p)/r,(\ln\ln n/\ln n)^3\}`$ for large $n$,

~~~math
             1-\Delta_k\ll\frac{k\ln(en/k)}{ng},\qquad
                  K\gg\frac{ng}{\ln(e/g)} .
~~~

For the second inequality use the first at the drop and monotonicity of $u\ln(e/u)$ on $[0,1]$. For instance at $u=cg/\ln(e/g)$ its value is at most $c(2+\ln(1/c))g$ for small fixed $c$. In particular (3) holds with a constant depending only on a fixed upper bound on $r/n$.
