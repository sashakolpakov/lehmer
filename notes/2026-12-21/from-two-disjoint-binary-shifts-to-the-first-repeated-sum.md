# From two disjoint binary shifts to the first repeated sum

Take an $n$-bit prime $p$, an $x$ of order at least $n$, and the ordinary set $Y$ of distinct subset sums of $1,x,\ldots,x^{n-1}$ in $`\mathbb F_p`$. The following test uses **only doubling and addition** once $Y$ has been formed. It uses no quotients of elements of $Y$ and no extra sites.

Find the first positive integer $a$ such that

~~~math
                         |Y+2^a Y|=|Y|^2.
~~~

Only $1\le a\le n$ need be tested in this problem. If there is no such $a$ in the range, count the test as passed. Otherwise put

~~~math
      Q(t)=\min\left\{k\ge2:
             |Y+2^tY+\cdots+2^{(k-1)t}Y|<|Y|^k\right\},
             \qquad Q=Q(a).
~~~

Thus $Q$ counts copies of $Y$ up to the first repeated sum **at the very same spacing that first separates two copies**. Two tuples count as different only if at least one value in $Y$ differs. Put $Q=0$ for an automatic pass.

## One integer to bound

**Uniform exponential growth is equivalent to an absolute upper bound on $Q$.** In the growth assertion $`\ln|Y|\ge\delta n`$ is required for every sufficiently large $n$ and every eligible pair, for some absolute $\delta>0$. To prove it, a bound on $Q$ at arbitrarily large bit lengths for all primitive roots at all but a vanishing fraction of primes of those lengths would already suffice.

In fact it suffices to force **one** collision with arbitrary shifts spaced by at least $a$ within a span of $C a$, for any absolute $C$. When there is no successful two-copy shift in the test range, the input passes automatically. We prove this stronger version below.

Write $`S=\ln|Y|`$, $s=S/n$ and $\lambda=\ln p$. If growth fails, for each sufficiently large $n$ there are $2^{n-o(n)}$ primes with a primitive root of rate $s\to0$ for which

~~~math
                 Q(a)=(1+o(1))\lambda/S .
~~~

There is a related result at the **actual minimizing pairs**. At $n=2^j$ minimize $`|Y|`$ over the eligible pairs. Under failure, outside a set of $j$ with finite sum of $1/j$, at every minimizing pair the first successful two-copy shift exists within the test range and, with $`b=a+\lceil3\log_2 n\rceil`$,

~~~math
           \boxed{\displaystyle
             \frac{a}{\ln n}\longrightarrow\infty,\qquad
             Q(b)=(1+o(1))\frac{\lambda}{S}.}                         \tag{1}
~~~

Even irregular shifts work. For fixed $`0<\epsilon<1`$, every list of nonnegative integers $`t_1<\cdots<t_k`$ with

~~~math
     t_{i+1}-t_i\ge b,\qquad
     t_k-t_1\le(1-\epsilon)\frac{\lambda}{S}a
~~~

satisfies

~~~math
                 \boxed{\displaystyle
                      \left|\sum_i 2^{t_i}Y\right|=|Y|^k .}           \tag{2}
~~~

The extra $`\lceil3\log_2 n\rceil`$ in the result for every minimizing pair pays for the variation in the degree. We have not removed it there.

## Where the first successful shift lies

Here is the elementary estimate behind the test. Suppose $\beta$ is a nontorsion algebraic unit of degree $d$ reducing to $x$, with log measure $H$, and suppose

~~~math
        nH\le S,\qquad d\ln n=o(S),\qquad 3S<\lambda
~~~

with $S\to\infty$. Work in $F=\mathbb Q(\beta)$ and use a prime of reduction. Write $A$ for the native binary sums. At each embedding $\sigma$ the moduli of all elements of $A-A$ are bounded by

~~~math
       B_\sigma=n\max(1,|\sigma\beta|^{n-1}),\qquad
       \sum_\sigma\ln B_\sigma\le S+d\ln n .
~~~

Thus every nonzero native difference has norm in absolute value strictly below $p$, and $`|A|=|Y|`$.

For two copies with multiplier $2^t$, the native sums have radii $`(1+2^t)B_\sigma`$. They are algebraic integers. The [box packing bound](the-height-and-distribution-of-all-projection-slopes.md#two-volume-bounds) gives

~~~math
         \ln |Y+2^tY|\le S+dt\ln2+d\ln n+C_0 d
~~~

for an absolute $`C_0`$. Hence $`dt\ln2\ge S-d\ln n-C_0d`$ is necessary for injectivity. Conversely take the least integer $t$ with $dt\ln2>S+d\ln n$. Then a proposed equality lifts exactly, since the log norm of a nonzero cross difference is at most

~~~math
                S+d\ln n+d\ln(1+2^t)\le2S+o(S)<\lambda .
~~~

In a native equality $`f_0+2^t f_1=0`$, with $`f_i\in A-A`$, the first difference is divisible by the rational integer $2^t$ in the ring of integers. If nonzero it has absolute norm at least $2^{td}>\exp(S+d\ln n)$, impossible. The second difference must then also be zero. This $t$ lies below $n$ for large inputs since $`3S<\lambda<n\ln2`$. We have proved

~~~math
       S-d\ln n-C_0 d\le da\ln2\le S+d\ln n+d\ln2.                    \tag{3}
~~~

In particular $d b\ln2>S+d\ln n$ for all sufficiently large inputs, and $b/a\to1$. The additional shifts in the definition of $b$ pay for both errors in (3).

## All separated shifts

Translate all shifts by $`-t_1`$, which is harmless modulo the odd prime. If two tuples have the same sum and the difference of the native sums is nonzero, its absolute norm has logarithm at most

~~~math
       S+d\ln n+d\ln k+d(t_k-t_1)\ln2.                              \tag{4}
~~~

Whenever (4) is below $\lambda$, equality must hold in $F$. If the tuples differ, retain the first nonzero digit difference and divide the equality by its power of two. That nonzero difference is divisible by $2^b$ since all subsequent shifts are at distance at least $b$. As before, (3) makes its norm too large. This proves exact injectivity whenever (4) is below $\lambda$.

Under failure of uniform growth the [degree estimates for minimizing pairs](products-of-consecutive-binary-sums-up-to-the-prime-size.md#degree-estimates-on-the-original-minimizing-pairs) give $s\to0$, $nH\le S$, $d\ln n=o(S)$ and $\lambda/S=O((\ln n)^3)$ outside the indicated exceptional set. These imply all hypotheses above. In (2) the number of terms is $O(\lambda/S)$ and (4) is at most $(1-\epsilon+o(1))\lambda$ by (3). This proves (2) and the lower bound for $Q(b)$ in (1), using $b/a\to1$. The reverse bound follows as soon as $kS>\lambda$ by counting.

## Exact spacing at a fixed unit

For fixed $\beta$ with $`0<H\le1/400`$, put $\mathcal O=\mathbb Z[\beta]$. Define

~~~math
  T_\sigma(n)=\sum_{i=0}^{n-1}|\sigma\beta|^i,
          \qquad m_n=\tfrac12\sum_{i=0}^{n-1}\beta^i .
~~~

There is a constant $`c_\beta>0`$ such that for sufficiently large $n$,

~~~math
       v\in\mathcal O,\qquad
       |\sigma v|\le c_\beta T_\sigma(n)\ \text{for all }\sigma
                        \quad\Longrightarrow\quad v\in A-A.          \tag{5}
~~~

Indeed the central coverage theorems [with a neutral embedding](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md) and [without one](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#statements) give every point of $\mathcal O$ within radii $`3c_\beta T_\sigma(n)`$ about $`m_n`$, for small enough $`c_\beta`$. The count congruence is satisfied by choosing a cardinality within $`O_\beta(1)`$ of $n/2$, since $\mathcal O/(\beta-1)\mathcal O$ is cyclic generated by one. The permitted radii in those theorems are comparable to $`T_\sigma(n)`$ by geometric summation.

There is an order point $y$ within radii $`c_\beta T_\sigma(n)`$ of $`m_n`$. In the embedding lattice first approximate $`\beta^{-\lfloor n/2\rfloor}m_n`$ by an order point with bounded error using a fixed fundamental domain, then multiply back by $\beta^{\lfloor n/2\rfloor}$. The resulting errors divided by $`T_\sigma(n)`$ tend to zero at every embedding, including the neutral ones. Thus both $y$ and $y+v$ are binary sums. This proves (5).

Suppose now (4) is below $\lambda$ and all successive gaps are at least $a$. If distinct tuples gave equality, their native difference would vanish. Its first nonzero digit difference $f$ would satisfy $f=2^a v$ with $v\in\mathcal O$, by the equality itself. We know $`|\sigma f|\le T_\sigma(n)`$, so $v\in A-A$ by (5) since $a\to\infty$ by (3) for a fixed unit. But $f$ remains nonzero modulo the prime. Hence $f=2^a v$ contradicts the very definition of $a$. This proves exact injectivity with no extra spacing.

## The criterion at primitive roots

Under uniform growth $k>\ln(2)/\delta$ forces a collision, so $Q$ is bounded and one can choose equally spaced shifts. Conversely fix $C\ge1$ and suppose growth fails. Use the [fixed-unit primitive root construction](fractional-shifts-of-ordinary-windows-at-one-primitive-root.md#choosing-the-primitive-root) with $`0<H<\min(1/400,\ln(2)/(C+4))`$ sufficiently small for the [native lower estimate](../2026-12-20/primitive-root-readings-from-independent-units.md#exact-binary-partitions-through-width-kn). At a positive fraction of primes at every sufficiently large bit length there is a primitive root reducing a unit from a fixed finite list with this same $H$. Here $nH\le S\le nH+O(\ln n)$ and $d$ is bounded. Indeed the native partition survives by the norm bound on differences. All hypotheses of (3) hold. For any shifts with gaps at least $a$ and span at most $Ca$ there are at most $C+1$ terms and (4) is at most $`(1+C)nH+O_C(\ln n)<\lambda`$, allowing constants depending on the fixed list. Thus there is no collision for any of the permitted choices. This proves both equivalences.

Finally take a sequence of such fixed choices with $H\to0$, moving to each choice sufficiently slowly that (5) applies and $`2^{-a}\le c_\beta`$ throughout its finite list, the prime fraction is at least $\exp(-\sqrt n)$, $d\ln n=o(S)$, $H^{-1}\le n$ and $S\sim nH$. At each stage these requirements can be imposed for every sufficiently large $n$, with relative errors tending to zero along the stages. Now (4) for equally spaced digits with step $a$ is below $\lambda$ whenever $k\le(1-\epsilon)\lambda/S$, for each fixed $\epsilon>0$ eventually, by (3). The exact-spacing argument and the counting upper bound prove the assertion about $Q(a)$ at $2^{n-o(n)}$ primes.

It remains open to force a repeated sum within any absolute number of these shifts. The bound (1) identifies how late the first repetition must be in a counterexample.

## An exact Abel identity

At any input and any positive spacing $t$, let $`U_i`$ be independent uniform draws from the **distinct elements** of $Y$. Put $z=2^t\bmod p$, $`F_0=0`$ and

~~~math
   W_j=\sum_{i=0}^{j-1} z^i U_i,\qquad F_j=H(W_j),\qquad
   c_j=H(U_0\mid W_{j+1})/S .
~~~

In this section $H$ denotes Shannon entropy in nats. The number $`c_j`$ measures the fraction of the first digit's entropy left unknown after observing the shifted sum. It increases weakly because the next digit adds independent noise. Its first positive index is $Q(t)-1$. Indeed at the first repeated sum the two first digits must differ, since otherwise subtracting them and dividing by $z$ gives an earlier repetition.

We have an exact identity and bounds for the whole series. For $`0<r<1`$,

~~~math
  \boxed{\begin{aligned}
        \sum_{j\ge0}(1-c_j)&=\frac{\ln p}{\ln |Y|},
        \\ Q(t)-1\ \le
        \ \frac{\ln\left((1-r)\sum_{j\ge0}c_jr^j\right)}{\ln r}
           &\le\frac{\ln p}{\ln |Y|}.
  \end{aligned}}                                                     \tag{6}
~~~

In fact $`S(1-c_j)=F_{j+1}-F_j`$ by conditioning on $`U_0`$. Also $`F_j\to\ln p`$ since every nontrivial additive Fourier coefficient of a digit has modulus strictly less than one ($0,1\in Y$), and the powers of $z$ permute the nonzero frequencies. At fixed $p$ the maximum of these finitely many moduli is below one. This proves the first identity by telescoping and implies $`c_j\uparrow1`$. Define an integer random variable $T$ by $`\Pr(T\le j)=c_j`$. Then the Abel average in (6) is $\mathbb E r^T$, the smallest possible value of $T$ is $Q(t)-1$, and $\mathbb E T=\lambda/S$. Jensen's inequality proves the second line.

For both sequences of spacings with $Q(t)\sim\lambda/S\to\infty$ above, (6) determines the middle expression up to a relative error tending to zero, uniformly over the entire interval $`0<r<1`$. In particular for $r=e^{-uS/\lambda}$ with fixed $u>0$ the Abel average tends to $e^{-u}$. One fixed argument also gives a Tauberian implication. If the middle expression at $r=1/2$ is at least $(1-o(1))\lambda/S$, then for fixed $\epsilon>0$,

~~~math
       c_{\lfloor(1-\epsilon)\lambda/S\rfloor}
                 \le 2^{-(\epsilon-o(1))\lambda/S}.
~~~

Indeed the expectation of $2^{-T}$ bounds the contribution of that event. If $\lambda/S\to\infty$, then $T/(\lambda/S)\to1$ in mean absolute deviation, since the negative deviation tends to zero in mean by the displayed bound and the positive deviation has the same mean.

Consequently a positive lower bound for the Abel average at $1/2$ at spacing $a$ is itself equivalent to uniform growth, assigning one to automatic passes. The upper estimate on the exponent in (6) proves necessity and the fixed-$`C`$ construction at primitive roots proves sufficiency. For each fixed positive integer $C$ it gives $Q(a)>C+1$ on a positive fraction of primes if growth fails, so that the Abel average there is at most $2^{-C}$. The missing estimate is a uniform lower bound, even on the restricted prime and root family in the criterion.
