# One extra step and the atomic mass of the phase distribution

We change the length of just one signed step, keeping all other steps fixed in law. A finite sum of the resulting changes tests uniform binary growth. On the selected slow inputs the same sum, normalized by the collision entropy, detects the critical Abel average. In the latter test the allowed multiples can grow arbitrarily slowly. The lower bound uses the information dimension of the phases to show that their first cosine moment cannot be reproduced by every multiple.

## A rational statistic in the prime cycle

Take a prime $p$ of bit length $n=\lceil\log_2 p\rceil$ and $x$ of order at least $n$. Read the positions $g_i=x^{i-1}$, $1\le i\le n$. Use $h,B,\mu,f_a,U_n$ from the [rational return test](a-rational-sum-for-the-width-of-the-return-transition.md#the-rational-sum), with $N=n$. In particular $nh$ is the log size of the binary support and $B(0)=e^{-n\mu}$ is the collision probability of two independent fair subset sums.

At index $1\le a\le n$, put $q=(1-(a/n)^2)/2$. Independently at each site use zero with probability $1-q$ and each of $\pm g_i$ with probability $q/2$. Let $C$ be the probability of returning to zero. For $1\le l<p$, let $m_l(a)$ be the return probability **after one more independent step** $\pm l g_i$, with a uniform position and a fair sign, divided by $C$. For an integer $1\le L<p$ define

~~~math
   V_n(L)=\sum_{a=1}^n\frac1a
              \min\left\{ f_a,\ m_1(a)-\min_{1\le l\le L}m_l(a)\right\}.
~~~

This is a nonnegative rational number. We prove two bounds.

* At every eligible input take $`L_*=\lfloor B(0)^{-1/2}\rfloor`$. Then $`1\le L_*<p`$ since $B(0)\ge1/p$. For absolute positive constants,

~~~math
               c h^2-C_0/n\ \le\ V_n(L_*)\ \le\ U_n\le h+5/n .      \tag{1}
~~~

Thus uniform growth is equivalent to a positive constant lower bound on $`V_n(L_*)`$ for all sufficiently large eligible inputs.

* On the [selected inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth, take **any** sequence $L\to\infty$ with $L<p$. This includes $`L_*`$ and also $L=n$. With $\mathcal A$ the [critical Abel average](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-prime-calculation),

~~~math
         \boxed{\displaystyle
          \mathcal A^2-o(1)\ \le\ \frac{V_n(L)}{U_n}
                                    \ \le 2\mathcal A+o(1).}           \tag{2}
~~~

In particular the vanishing of either quantity in (2) forces the other to vanish. The normalization matters since $U_n$ itself tends to zero on these inputs.

## Proof at all primes

Use the continuous parameter $t=-\ln(a/n)$, and allow arbitrary $t\ge0$, so $q=(1-e^{-2t})/2$. For uniform frequency $\xi$ put

~~~math
       c_i=\cos(2\pi \xi g_i/p),\quad X(\xi)=\frac1n\sum_i c_i,
       \qquad
       C=B(e^{-2t})=\mathbb E\prod_i(1-q+q c_i).
~~~

Write $\nu_t$ for the law of density $\prod_i(1-q+q c_i)/C$. Then $m_l=\mathbb E_{\nu_t}X(l\xi)$ by Fourier inversion. In particular $0\le m_l\le1$, with the lower bound coming from the return probability. Write $F(t)=-n^{-1}\ln C$, $f=F'$. We use the [survival function calculation](a-rational-sum-for-the-width-of-the-return-transition.md#a-decreasing-function-from-one-polynomial), so $f$ decreases from one to zero, $F(\infty)=\mu$, $F(t)\le t$ and $f(t)=f_a$ at the grid points.

First $F(1)\ge\gamma\mu$ for $\gamma=(1-e^{-2})/192$. To see this, let $H(J)$ be the Shannon entropy in nats of a sum of independent fair bits on a set of sites $J$, and put $w_i=H([i])-H([i-1])$. These increments lie in $[0,\ln2]$ and

~~~math
          H(J)\ge\sum_{i\in J} w_i,\qquad
                \sum_i w_i\ge n\mu .
~~~

Indeed the increment on adding a bit is its mutual information with the new sum. Adding independent summands to the earlier sum only decreases this information by data processing. The second inequality follows by Jensen's inequality comparing Shannon and collision entropy.

At $t=1$ the signed walk is the difference of two independent fair words on a common random mask retaining each site independently with probability $\rho=1-e^{-2}$. On each fixed mask $J$ the collision probability is at most $e^{-H(J)/96}$ by the [largest atom bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Thus

~~~math
      B(e^{-2})\le\prod_i(1-\rho+\rho e^{-w_i/96})
                \le \exp\left(-\rho\sum_i w_i/192\right).
~~~

This proves the claim.


Take $\gamma\mu/4\le t\le\gamma\mu/2$. By monotonicity of $f$ we have $f(t)\ge F(1)-F(t)\ge\gamma\mu/2$. Also $m_1\gg\mu$. In fact, omit factor $i$ in the density, renormalize, and write $v,w$ for the resulting means of $c_i,c_i^2$. By Fourier positivity $v\ge0$ and $w\ge1/2$ using the double angle. Restoring the factor gives

~~~math
    \mathbb E_{\nu_t}c_i=
        \frac{v+w\tanh t}{1+v\tanh t}\ge\frac{\tanh t}4 .
~~~

For each site and sign the $`L_*`$ possible extra displacements are distinct, so the sum of their unnormalized return probabilities is at most one. Consequently

~~~math
       \min_{1\le l\le L_*}m_l\le 1/(L_* C)
                 \le 2\exp(nt-n\mu/2)\le2e^{-n\mu/4}.
~~~

There are $\gg n\mu-O(1)$ grid points in this interval of $t$, each with $1/a\ge1/n$. Thus $`V_n(L_*)\ge c_1\mu^2-O(1/n)`$, using $\mu e^{-n\mu/4}=O(1/n)$. Now (1) follows from $h/96\le\mu\le h$ and the bound for $U_n$.

## How the higher harmonics enter

Put $M=nh$ on the selected inputs and pass to any subsequence with [limiting pressure](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#what-is-needed-from-the-generating-function) $P$. Then $\mathcal A\to A=P(1)$. At a positive differentiability point $\lambda$ of $P$ write

~~~math
             s=P'(\lambda),\qquad I=\lambda s-P(\lambda).
~~~

At any parameters $t/h\to\lambda$ we have

~~~math
    X\to s \quad\text{in }\nu_t\text{-probability},\qquad
    \frac1M\ln\frac{d\nu_t}{dU}\to I
            \quad\text{in }\nu_t\text{-probability},                 \tag{3}
~~~

where $U$ is uniform. Indeed the log unnormalized density is $\lambda M(X-1)+o(M)$ uniformly. For the exponential tilt proportional to $e^{\lambda MX}$, exponential Markov bounds with the two nearby parameters $\lambda\pm\eta$ give exponentially small tails at speed $M$ outside any fixed neighborhood of $s$. The change of law costs $e^{o(M)}$. This proves (3). Moreover

~~~math
           m_1\to s,\qquad
           f(t)=e^{-2t}\mathbb E_{\nu_t}
                  \frac1n\sum_i\frac{1-c_i}{1-q+qc_i}\to1-s .
~~~


We claim that

~~~math
                   \limsup \min_{1\le l\le L}m_l\le I .               \tag{4}
~~~

Indeed use the empirical measure giving mass $1/n$ to each phase $\xi g_i/p$ modulo one. The [information dimension proof](the-information-dimension-of-tilted-phase-distributions.md#entropy-before-and-after-tilting) applies verbatim with (3) as its density estimate. More explicitly, at fixed resolution $B\ge2$ the uniform probability that its bin entropy falls below $(1-I-\epsilon)\ln B-3$ is at most $e^{-(I+\epsilon+o(1))M}$ by the histogram bound there. On the event where the density in (3) is at most $e^{(I+\epsilon/2)M}$ this probability still tends to zero after tilting. The complement of that event has vanishing tilted probability. In any limit in law of the empirical measures, the total atomic mass is therefore at most $I$ almost surely, by the [bin entropy and atom argument](the-information-dimension-of-tilted-phase-distributions.md#the-phase-distribution-in-the-prime).

Take a subsequence realizing the limsup in (4), and by compactness a further one along which the empirical measures converge in law. Let $\sigma$ be the expectation of the limiting random measure. For each fixed $K$, eventually $L\ge K$ and the minimum is bounded by the mean of $m_1,\ldots,m_K$. Passing to the limit bounds the limsup by

~~~math
               \int\frac1K\sum_{l=1}^K\cos(2\pi l y)\,d\sigma(y).
~~~

Sending $K$ to infinity gives $`\sigma(\{0\})\le I`$ by the geometric sum and bounded convergence. This proves (4).

The [spectral rate bound](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#one-spectral-cutoff-is-enough) gives $s-I\ge A\min(s,1-s)$ for $0<s<1$, since $\lambda$ maximizes $v s-P(v)$. At $s=0$ or $1$ use $I\le s$ from $`P(v)\ge(v-1)_+`$. As $A\le1$, the expression

~~~math
                G_n(t)=\min\{f(t),m_1-\min_{1\le l\le L}m_l\}
~~~

has liminf at least $A\min(s,1-s)$ and limsup at most $\min(s,1-s)$ along every sequence with $t/h\to\lambda$.


## Summing over the grid

For $\lambda>0$ put $y=e^{-\lambda h}$, $a=\lceil ny\rceil$, $y_a=a/n$, $t_a=-\ln y_a$. The change of variables gives exactly

~~~math
       V_n(L)/h=\int_0^\infty (y/y_a)G_n(t_a)\,d\lambda .
~~~

The same formula with $f$ in place of $G_n$ gives $U_n/h$. At fixed $\lambda$ we have $t_a/h\to\lambda$ since $nh\to\infty$. On compact intervals the integrands are bounded by one. For $f$ the pointwise limit almost everywhere is $1-P'(\lambda)$, whose integral is one by $P(T)=T-1+o(1)$ as $T\to\infty$. Since $U_n/h\to1$ by the [selected estimates](a-rational-sum-for-the-width-of-the-return-transition.md#recovering-the-abel-average), there is no mass lost at infinity. This also controls the tails for $G_n\le f$. Thus with $s=P'(\lambda)$ almost everywhere and $`J=\int_0^\infty\min(s,1-s)\,d\lambda`$ we obtain

~~~math
        AJ\le\liminf V_n(L)/U_n\le\limsup V_n(L)/U_n\le J .
~~~

Finally $`\int_0^1s\,d\lambda=\int_1^\infty(1-s)\,d\lambda=A`$, so $J\le2A$. Also $`J\ge\int_0^\infty s(1-s)\,d\lambda\ge A`$. For the last bound take any subgradient $v$ of $P$ at one. On the first interval $1-s\ge1-v$ and on the second $s\ge v$. Adding gives $(1-v)A+vA=A$. This proves (2) by subsequence extraction.

The lower bound for the unnormalized statistic still allows decay when $h\to0$. A uniform positive bound in (1) remains open.
