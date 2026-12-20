# The collision rate on a random set of powers

Suppose uniform exponential growth fails. Work on the [selected near-minima in the original prime](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). Write $n$ for the bit length of the prime $p$, $x$ for the selected multiplier and $Y$ for the number of ordinary binary sums on the first $n$ powers of $x$. Put $M=\ln Y$. We have $M\to\infty$, $M=o(n)$ and $\ln n=o(M)$.

## A count with exactly k positions

Choose a uniform $k$-subset $J$ of the positions. On $J$ choose two independent binary words with independent digits of bias $t\in(0,1)$. Let $C(J)$ be the probability that they have the same sum, with the set $J$ held fixed, and $C_k=\mathbb E_J C(J)$. Write $q=2t(1-t)$ and $a=(1-q)/q$.

**Theorem.** For each fixed bias and $k/M\to\lambda>0$,

~~~math
 \boxed{\begin{aligned}
   -\frac{\ln C_k}{M}&\longrightarrow
       R_q(\lambda)=
        \begin{cases}
          -\lambda\ln(1-q)&\lambda\le a,
          \\ \lambda-a-\lambda\ln(q\lambda)&a\le\lambda\le a+1,
          \\ 1&\lambda\ge a+1 ,
        \end{cases}
      \\ \frac{C_{k+1}}{C_k}&\longrightarrow
                   \min(1,\max(1-q,q\lambda)).
 \end{aligned}}                                                       \tag{1}
~~~

For fair bits the two breakpoints are **$`M`$ and $2M$ positions**. In particular the following statements hold with probability tending to one over the choice of $J$, writing $Y_J$ for the number of ordinary binary sums on $J$.

* For $k/M\to\lambda\in(0,1]$, $\ln Y_J=k\ln2-o(M)$.
* For $k/M\to\lambda\ge2$ finite, $\ln Y_J=M-o(M)$.
* For $1<\lambda<2$, $\ln Y_J\ge(\lambda-1-\lambda\ln(\lambda/2)-o(1))M$.

The rate in (1) is exact for the **average collision probability**. The middle range only gives a lower bound for the typical log support.

## Sampling without replacement

For a uniform frequency $\xi$ in the prime field put

~~~math
     X=\frac1n\sum_{j\lt n}\cos(2\pi\xi x^j/p),\qquad
     w_j=1-q+q\cos(2\pi\xi x^j/p),\qquad
     w=1-q+qX .
~~~

Thus $0\le w_j\le1$. By Fourier inversion, $C_k=\mathbb E_\xi A_k(\xi)$ where $A_k$ is the mean of $\prod_{j\in J}w_j$ over $k$-subsets, with $A_0=1$. Given a set of $s$ positions, the mean of the weights on the others is within $s/(n-s)$ of $w$. Sample successively and use nonnegativity to get

~~~math
         (w-s/(n-s))_+ A_s\le A_{s+1}
                           \le (w+s/(n-s))A_s .                      \tag{2}
~~~

For $w$ bounded below by a positive constant, $\ln A_k=k\ln w+O(k^2/n)$ uniformly, with a constant depending on that lower bound. The error is $o(M)$. Everywhere $A_k\le(w+k/(n-k))^k$.

The [spectral consequence of the pressure law](the-critical-abel-average-vanishes-at-the-selected-primes.md#the-abel-average-and-the-spectrum) gives $\Pr(X\ge u)=\exp(-(u+o(1))M)$ for every fixed $0<u<1$. It follows that

~~~math
         \frac{\ln C_k}M\longrightarrow
                  \max_{0\le u\le1}\{\lambda\ln(1-q+qu)-u\}.         \tag{3}
~~~

For the lower bound restrict to $X\ge u$, apply (2), and allow either endpoint by continuity. For the upper bound the event $X\le0$ costs at most the value at zero in the logarithmic estimate. Divide $[0,1]$ into finitely many intervals and in each use the weight at the right endpoint and the tail bound at the left endpoint, using probability one at zero. Refine the partition after taking the limit.

The maximizer in (3) is unique, at $`u_*=\min(1,\max(0,\lambda-a))`$. Under the frequency law weighted by $A_k/C_k$, $X$ converges in probability to $`u_*`$. Indeed the upper bound loses a fixed positive amount in the exponent outside each neighborhood on $[0,1]$. For $X\le-\eta$ with any $0<\eta<1$ the weight is strictly smaller than at zero by a fixed amount. Thus (2) at $s=k$ gives $`C_{k+1}/C_k\to1-q+qu_*`$. Substitution in (3) gives the first line of (1).

## Retaining the log support in disjoint sets

By Cauchy–Schwarz $Y_J\ge1/C(J)$. Markov's inequality gives, for every fixed $\eta>0$,

~~~math
       \Pr\{\ln Y_J<(R_q(\lambda)-\eta)M\}
                         \le \exp(-(\eta+o(1))M).
~~~

Use fair bits and $Y_J\le\min(2^k,Y)$ for the statements following (1). The conclusion holds simultaneously in any prescribed family of $\exp(o(M))$ samples of size $k$ with uniform marginals, without any independence requirement, by a union bound and then a diagonal choice of $\eta\to0$.

In particular divide a uniform random permutation of the positions into $\lfloor n/(2M)\rfloor$ parts of sizes differing by at most one. Every size is asymptotic to $2M$ and the number of parts is at most $n$. With probability tending to one **all parts** satisfy $\ln Y_J=(1-o(1))M$. The argument also works for a partition at size $M$ with the conclusion $\ln Y_J=(\ln2-o(1))M$. It allows the number of parts to grow precisely because $M=o(n)$ on this hypothetical sequence. The result does not rule out that sequence.

## A one-sided theorem at every prime

There is also a version that does not require selection at a minimum. For **any** odd prime $p$ and any $x$ of order at least $n=\lceil\log_2p\rceil$, let $\gamma$ be the [local cutoff](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle), the minimum of $1/100$ and the log measures of all nontorsion units of degree at most $n/20$ reducing to $x$. Take any $0<\sigma\le\gamma$ tending to zero. In particular for all sufficiently large $n$ we can use $\sigma=c(\ln\ln n/\ln n)^3$ with a sufficiently small absolute $c>0$ by the degree bound in the linked estimate.

Start with an arbitrary prescribed set $I$ of $m$ of the first $n$ positions. The following bounds hold uniformly. Put $D=m\sigma$. For a uniform $k$-subset of $I$ use the same definition of $C_k$ as before. If $D\to\infty$ and $k/D\to\lambda>0$, then

~~~math
          \boxed{\displaystyle
           \liminf\frac{-\ln C_k}{D}\ge R_q(\lambda).}               \tag{4}
~~~

For example, keeping $\lfloor D\rfloor$ positions gives log support at least $(\ln2-o(1))D$ with probability tending to one. Keeping $\lfloor 2D\rfloor$ gives at least $(1-o(1))D$ with probability tending to one. Moreover on the entire set $I$ even the largest probability of a sum of independent bits of any fixed bias $0<t<1$ satisfies

~~~math
          \max_y\Pr\left(\sum_{i\in I}b_i x^i=y\right)
                          \le\exp(-(1-o(1))D).                       \tag{5}
~~~

To prove these bounds use $X_I=m^{-1}\sum_{i\in I}\cos(2\pi \xi x^i/p)$. We claim that

~~~math
            \ln\mathbb E e^{D X_I}
                          \le\ln Z_I(\sigma/2)+O(m\sigma^2)=o(D).
~~~

The first inequality uses the product comparison of exponential and linear factors. Along any subsequence where $\sigma/\gamma\to0$ this follows from the [sparse bound (1)](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle). If every mask has large support use the [quadratic bound](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#when-all-masks-already-have-large-support). In the remaining case use the [transfer (3)](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#transferring-the-signed-series) at digit probability $\sigma/(1+\sigma)$. Its log cost is $O(m\sigma^3)$. At the lifting unit of log measure $H\ge\gamma$, the [comparison for arbitrary gaps](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#arbitrary-gaps-between-the-selected-positions) costs at most $mP_\alpha(\sigma)$. If $H\to0$, convexity and the [full pressure law](the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) give

~~~math
               P_\alpha(\sigma)/\sigma
                       \le P_\alpha(H)/H=o(1).
~~~

If $H$ stays bounded below, use the inverse cube bound in the same comparison. These cases suffice by subsequence extraction.

Consequently $\Pr(X_I\ge u)\le\exp(-(u-o(1))D)$ for each $0<u<1$. The upper-bound proof in (2)–(3) with $m,D$ in place of $n,M$ proves (4). For (5), a single characteristic factor satisfies

~~~math
       |1-t+t e^{\mathrm i y}|
            \le \exp(-t(1-t)(1-\cos y))
            \le \exp(-\sigma(1-\cos y))
~~~

eventually. Multiply, average and use Fourier inversion and the claim. The dependence of $D$ on a vanishing scale still allows $D=o(m)$.
