# Comparing the multiplicities of two uniformly chosen subsets

## One open counting inequality

Fix **one** integer $k\ge256$. At an $N$-bit prime $p$ take $x$ of multiplicative order at least $N$ modulo $p$. For every subset $`U\subseteq\{0,\ldots,N-1\}`$ put

~~~math
     s(U)=\sum_{i\in U}x^i\bmod p,\qquad
     r(y)=\#\{U:s(U)=y\},\qquad
     A=\{y:r(y)>0\}.
~~~

Test only the inputs satisfying

~~~math
                        2^N\le |A|^k\le 4^N.                          \tag{1}
~~~

Let $m$ be the least positive integer such that $4^k m^2\ge N$. Count ordered pairs of subsets with a large multiplicity ratio,

~~~math
        B=\#\{(U,V):r(s(U))\ge 2^m r(s(V))\}.
~~~

**Sufficient inequality.** At arbitrarily large $N$, prove for every tested multiplier at every $N$-bit prime that

~~~math
                         \boxed{2^{3^k} B\ge 4^N.}                    \tag{2}
~~~

Allowing an $o(1)$ fraction of exceptional primes at those bit lengths gives the same implication. Equivalently, take two independent uniform subsets. The indicated comparison need hold with probability only $2^{-3^k}$, a fixed positive number once $k$ is chosen. Uniformity here is over subsets, so the probability of sampling a given sum $y$ is $r(y)/2^N$.

**Theorem.** If (2) holds as stated for one $k\ge256$, then every nontorsion algebraic unit satisfies

~~~math
                        \ln M(\alpha)>\frac{\ln2}{100k}.             \tag{3}
~~~

In particular there is an absolute $c>0$ such that $`|A|\ge e^{cN}`$ at all sufficiently large bit lengths and all multipliers of order at least the bit length. Conversely, this uniform growth makes (1) empty for every sufficiently large fixed $k$, so the existence of a $k$ as in (2) is equivalent to uniform growth. The inequality is open.

The [variance from the Abel coefficients](the-variance-from-a-power-of-the-abel-difference.md#a-sharp-interval-and-a-comparison-using-only-the-prime-cycle) measures the spread of $\ln r(s(U))$. The test here counts pairs directly, using a normal limit to turn an upper bound on variance into a much smaller upper bound on this tail under failure.

## Choosing a source in the band

Suppose (3) fails. We can first take a unit $\beta$ with positive log measure at most $(\ln2)/(100k)$ whose positive powers all have the same degree as $\beta$. Indeed if a power drops degree, take the relative norm to the field of the power. Each conjugate over this field is the original unit times a root of unity. Thus the norm remains nontorsion and has smaller degree. Its log measure is at most that of the previous unit, by grouping the embeddings and using $`\ln^+|\prod z_i|\le\sum\ln^+|z_i|`$ in each group. Iteration terminates.

Powering $\beta$ now multiplies its log measure by the exponent. Using the first exponent reaching the lower endpoint gives a fixed unit $\alpha$ with log measure $H$ satisfying

~~~math
                    1.01\frac{\ln2}{k}\le H\le1.02\frac{\ln2}{k}.
~~~

Let $`I_N`$ be the negative log probability of a realized fair binary sum of length $N$ at $\alpha$. Write $h,v$ for the limiting mean and variance per site. By the [native limit theorem (8)](../2026-12-18/a-square-root-window-for-the-first-bit-at-reducing-primes.md#a-central-limit-theorem-for-the-native-word),

~~~math
                        \frac{I_N-Nh}{\sqrt N}
                            \Longrightarrow \mathcal N(0,v).          \tag{4}
~~~

This includes a point mass when $v=0$. For $t=1+\lfloor1/(2H)\rfloor$ and $D=\pi^2(t-1)e^{-2tH}$, the [erasure inequalities (3) and (6)](../2026-12-18/an-exponentially-narrow-first-bit-transition.md#variance-after-erasing-one-group) give

~~~math
        0\le H-h\le\frac2{t(e^D-1)},\qquad
        v\le\frac4{e^D-1},\qquad
        D\ge\frac{\pi^2}{2\mathrm e H}-8>2.56 k-8 .
~~~

In the last step use $\pi^2/(2\mathrm e\cdot1.02\ln2)>2.56$. As $tH\ge1/2$ and $k\ge256$, these imply

~~~math
               h> (\ln2)/k,\qquad v\le8e^{8-2.56k}.                 \tag{5}
~~~

## Preserving the whole experiment at a prime

Write $d=\deg\alpha$. At any reducing root $x$ of the minimal polynomial of $\alpha$ at an $N$-bit prime, the entire partition of subsets by equal sums agrees with that at $\alpha$ for sufficiently large $N$. Indeed a difference nonzero at $\alpha$ has nonzero integer norm of modulus at most $`(2N)^d e^{NH}<2^{N-1}`$. Reduction to zero would force divisibility by $p$. The same argument using $\alpha^i-1$ for $`1\le i<N`$ gives the order condition.

Consequently $`Nh\le\ln |A|\le NH+d\ln(6N)`$ by entropy subadditivity and the [embedding box count](exponential-precision-at-the-abel-maximum.md#the-rate-before-reduction). Thus (1) holds eventually. The [fixed-field prime count](exponential-precision-at-the-abel-maximum.md#obtaining-every-small-band) gives a positive proportion of primes admitting such a root at **every** sufficiently large bit length. The proportion may depend on the chosen unit.

At these primes $\ln r(s(U))$ has the law of $`N\ln2-I_N`$. For an independent copy $`I_N'`$ we therefore have

~~~math
          \frac B{4^N}=\Pr(I_N'-I_N\ge m\ln2)
           \longrightarrow
                  \Pr\{\mathcal N(0,2v)\ge 2^{-k}\ln2\}.              \tag{6}
~~~

This uses independence in (4) and continuity at a strictly positive threshold. If $v=0$ the limit is zero. Otherwise the Gaussian exponential moment bound and (5) bound the limit above by

~~~math
       \exp\!\left(-\frac{(\ln2)^2}{4v\,4^k}\right)
      \le \exp\!\left(-\frac{(\ln2)^2}{32e^8}
                             \frac{e^{2.56k}}{4^k}\right)
       <2^{-3^k}.
~~~

For the strict comparison it suffices that $(2.56-\ln12)k>8+\ln(32/\ln2)$, which holds already at $256$ and is increasing. Hence (2) fails eventually at every one of these roots. This contradicts the hypothesis even with its exceptional primes, proving (3). The [unit criterion](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) gives the stated growth consequence.
