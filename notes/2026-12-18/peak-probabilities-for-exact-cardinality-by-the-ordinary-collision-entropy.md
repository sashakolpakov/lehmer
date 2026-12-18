# Peak probabilities for exact cardinality by the ordinary collision entropy

Take $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$ of order $r\ge n$. From a prescribed set $J$ of $m$ positions in $[0,n)$ choose a uniform $k$-subset $I$. Let $P_{J,k}$ be the largest probability of an endpoint $\sum_{i\in I}x^i$ and $C_{J,k}$ the probability of equality for two independent samples. Put $s=\min(k,m-k)>0$. Let $E_n$ be the negative log collision probability for independent fair bits on all $n$ sites. Define
~~~math
 v=E_n/n,\qquad
 \gamma=\max\left(h_{\lfloor n/2\rfloor},\frac nr,\frac v{\ln(e/v)}\right)
~~~
where $h_D$ is the least log Mahler measure of a nontorsion algebraic unit of degree at most $D$. At every sufficiently large prime, simultaneously for all such $x,J,k$ and with absolute $c,C>0$,
~~~math
 \begin{aligned}
  -\ln C_{J,k} &\ge s\ln(m\gamma/s)-Cs,
  \\ -\ln P_{J,k} &\ge \tfrac12 s\ln(m\gamma/s)-Cs,
  \\ -\ln P_{J,k} &\ge c s\ln(1+m\gamma/s).
 \end{aligned}                                                           \tag{1}
~~~
In particular, at orders $n\le r\le Bn$ and $s=o(m)$, the collision entropy is $s\ln(m/s)+O_B(s)$ since there are $\binom ms$ inputs. The Shannon entropy and log support lie between this entropy and $\ln\binom ms$. At **all** eligible orders these three quantities are asymptotic to $\ln\binom ms$ whenever $\ln(m/s)/\ln\ln n\to\infty$, by $h_{\lfloor n/2\rfloor}\gg(\ln\ln n/\ln n)^3$. The factor $1/2$ in the peak estimate is sharp.

On every prescribed set $J$ of distinct powers, write $E_J$ for the fair collision entropy on just these positions. There is also a direct estimate
~~~math
               -\ln P_{J,k}\ge \frac{s E_J}{2m}
                       \ge \frac{s E_n}{4(2n-1)}.                         \tag{2}
~~~
It holds at every word length and every prime with $x\ne0$ as long as the powers at sites in $J$ are distinct. For the full set of sites, the first lower bound is simply $s E_n/(2n)$. The estimates at order comparable to $n$ give exponential growth on the central layer. The order term decays as $r/n\to\infty$, where uniform positivity of the ordinary entropy rate remains open. [Earlier estimates at the original width](pointwise-mixing-of-fixed-cardinality-subset-sums-of-powers.md#the-probability-of-an-individual-sum-at-the-original-width) · [Explicit degree bound](https://arxiv.org/abs/1211.3110)

## Direct comparison with a fair word

Complementation subtracts the endpoint from the sum of all sites, preserving probabilities. Use $k=s\le m/2$ and let $q=s/m$. Two independent Bernoulli-$`q`$ words on $J$ have collision probability at most
~~~math
 \exp\!\left(-\frac{1-\rho}{1+\rho} E_J\right)
 \le \exp(-2q E_J),\qquad \rho=(1-2q)^2.
~~~
Indeed their difference law equals that of two fair words with independent coordinate pairs of correlation $\rho$. For each fair endpoint fiber of mass $a$, Bonami–Beckner bounds its noise stability by $a^{2/(1+\rho)}$. Summing uses interpolation between moments one and two. Finally $(1-\rho)/(1+\rho)=2q(1-q)/(1-2q+2q^2)\ge2q$ since $q\le1/2$. [Noise inequality, equation (5)](../2026-12-11/the-collision-cost-at-the-transition-between-central-and-off-center-subset-sums.md#how-tilting-the-bit-weights-changes-the-collision-entropy)

Write $t=m-s$ and $\pi_s=\binom ms q^s(1-q)^t$. The probability that both biased words have size $s$ and hit a given most likely endpoint of that layer is $\pi_s^2 P_{J,s}^2$. We have
~~~math
           \pi_s\ge \sqrt{\frac{s+t}{8st}}\ge \frac1{t+1}\ge P_{J,s}.
~~~
For the first inequality put $A_j=j!e^j/j^{j+1/2}$. Then $\pi_s\sqrt{st/(s+t)}=A_{s+t}/(A_s A_t)$ increases in each argument from $A_2/A_1^2=1/\sqrt8$, since $A_{j+1}/A_j=e/(1+1/j)^{j+1/2}$ increases. To see this, differentiate $(u+1/2)\ln(1+1/u)$ and bound $\int_u^{u+1} dz/z$ above by the trapezoid rule. The middle inequality uses $(s+t)/s\ge2$ and $(t+1)^2\ge4t$. The last follows by revealing $s-1$ positions of a uniformly ordered sample. At most one remaining position gives a prescribed sum because the powers are distinct.

Consequently $P_{J,s}^4\le\pi_s^2 P_{J,s}^2\le\exp(-2q E_J)$. The entropy cover by translates gives $E_J\ge m E_n/[2(2n-1)]$ and proves (2). [Fair collision estimate on a mask, equation (1)](../2026-12-09/fair-collision-growth-on-every-mask-in-the-multiplicative-order-band.md)

## Rank at the original prime

Let $b$ be the maximum number of positions in $[0,n)$ whose powers have all binary subset sums distinct. We use
~~~math
                              b\gg n\gamma .                              \tag{3}
~~~
First, $e^{E_n}$ is at most the full support size, itself at most $\sum_{j=0}^b\binom nj$. This follows by taking the lexicographically first representative for each endpoint and using Sauer–Shelah, since every shattered set is dissociated. Inverting $v\le(b/n)\ln(en/b)$ gives $b/n\gg v/\ln(e/v)$. [Representative argument](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#testing-a-largest-native-dissociated-set)

The remaining terms only need proof when $v$ is smaller than an absolute constant. The original-width inverse gives one nontorsion unit $\alpha$ whose minimal polynomial reduces to zero at $x$. On **every** mask of $l$ sites each modular fiber contains at most $\exp(\eta l)$ distinct characteristic-zero endpoints, where $\eta\to0$ uniformly as $v\to0$. Take a largest native dissociated mask of size $R$. It gives at least $2^R e^{-\eta R}$ modular endpoints, at most $\sum_{j=0}^{\min(b,R)}\binom Rj$. Thus $b\ge R/3$ for sufficiently small $v$ by the binomial tail bound. The dependence of the projection error on $l$ makes this valid also for $R=o(n)$. [All masks in the observed-atom lift](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#the-prime-and-the-original-endpoint-probabilities)

Write $d=\deg\alpha$ and $H=\ln M(\alpha)$. The first $\min(d,n)$ powers are independent, so $\min(d,n)\le R\le3b\le3E_n/\ln2$, where the last inequality follows by conditioning on every bit outside a largest modular dissociated set. Hence $d\le n/2$ for sufficiently small $v$. The dyadic stride construction gives $R\gg n\min(1,H)$. The nonzero integer norm of $\alpha^r-1$ is divisible by $p$ and at most $2^d e^{rH}$ in magnitude. Therefore $H\ge(\ln p-d\ln2)/r\gg n/r$, and $H\ge h_{\lfloor n/2\rfloor}$. This proves (3). [Native rank from dyadic strides](../../research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md#erasing-positions-from-prescribed-supports)

## Two coefficient extractions on a prescribed set of sites

By complementation use $k=s\le m/2$. Set $B=2n/b$, $e(u)=e^{2\pi i u}$ and $F_a(z)=\prod_{i\in J}(1+ze(ax^i/p))$. Fourier inversion and Parseval give
~~~math
 \binom ms^2 C_{J,s}
 =\frac1p\sum_a |[z^s]F_a(z)|^2
 \le z^{-2s}\int_0^1\frac1p\sum_a |F_a(ze(t))|^2\,dt
 \qquad(0\lt z<1).
~~~
Use every translate of a largest dissociated mask by integers from $1-n$ to $n-1$, clipped to $J$, and one empty mask. Each mask is still dissociated and every site appears $b$ times. Hölder with $2n$ equal exponents bounds the average for fixed $t$ by the geometric mean of averages of products of factors $|1+ze(u)|^{2B}$ over the masks, where $u=t+ax^i/p$. By convexity in $\cos(2\pi u)$ each factor lies below its affine chord. In multiplying the chords the frequency average kills every nonconstant term by dissociation. The constant term per site is
~~~math
             \frac{(1+z)^{2B}+(1-z)^{2B}}2\le\cosh(2Bz)\le e^{2B^2z^2}.
~~~
The average mask size is $m/B$. Taking $z^2=s/(2mB)$ and using $\binom ms\ge(m/s)^s$ yields $C_{J,s}\le(2e B s/m)^s$, with $e$ in this last expression the base of natural logarithms. This and $P_{J,s}^2\le C_{J,s}$ give the first two estimates in (1). [One coefficient extraction and clipped translates](../2026-12-16/ordinary-subset-sums-at-the-critical-sparse-cardinality.md#either-the-sparse-layer-already-spreads-or-all-its-fibers-lift)

For the dense range let $q=s/m$ and $\theta=\min(q(1-q),1/B)$. The modulus of each Bernoulli factor is at most $\exp[-\theta(1-\cos(2\pi u))]$. The same masks and the exponential chord give an integrated modulus at most
~~~math
                 e^{-m\theta}\cosh(B\theta)^{m/B}\le e^{-m\theta/2}.
~~~
Conditioning on size $s$ costs at most $C\sqrt m$ by Stirling. Also $P_{J,s}\le1/(m-s+1)$ by revealing $s-1$ positions in a uniformly ordered sample, because the powers are distinct. The latter bound absorbs the logarithmic loss in the former, giving $-\ln P_{J,s}\gg\min(s,m/B)$. Combining with the sparse peak estimate gives the last bound in (1).

## Sharpness for the largest atom

For each sufficiently large even $n$, take an $n$-bit prime $p\equiv1\bmod n$, available by Siegel–Walfisz, and a multiplier of order exactly $n$. Among its first $n$ powers the pairs at distance $n/2$ are opposites. At even $s=o(n)$ the zero endpoint alone has mass at least $\binom{n/2}{s/2}/\binom ns$, so
~~~math
                  -\ln P_{[0,n),s}=\tfrac{s}{2}\ln(n/s)+O(s).
~~~
This matches (1) even though the collision entropy is $s\ln(n/s)+O(s)$. [Siegel–Walfisz, Theorem 10.11](https://kskedlaya.org/ant/chap-errorbounds2.html)

## Nonzero targets and higher moments

Continue to count the smaller side of size $s$. Write $N_y$ for the number of its subsets with sum $y$. For $y\ne0$,
~~~math
                         nN_y^2\le (Cn/(s\gamma))^s .                      \tag{4}
~~~
Indeed, translating each such subset by $j=0,\ldots,n-1$ gives $N_y$ representations of each of $n$ distinct values $x^jy$ on $[0,2n)$. The total number of ordered collisions there is at least $nN_y^2$. The coefficient extraction above applies on this longer word with $m=2n$ and $B=3n/b$, using translates from $1-n$ to $2n-1$ plus the empty mask. Each individual translated mask is dissociated even if there are repeated powers in the longer word. Multiply the resulting collision bound by $\binom{2n}s^2\le(2en/s)^{2s}$ to obtain (4). When counting the larger side, the exceptional target is the sum of all sites in $J$.

Thus for the full word with $n\le r\le An$, the masses $p_y=N_y/\binom ns$ satisfy
~~~math
             -\ln\max_{y\ne0}p_y\ \ge\ \tfrac{s+1}2\ln(n/s)-O_A(s).
~~~
For odd $s=o(n)$ the antipodal example attains this bound within $O(s)$ at each $y=x^i$. Take site $i$ together with $(s-1)/2$ pairs from the other $n/2-1$ pairs.

For the same order range and any prescribed mask, the Rényi entropy $H_\alpha$ of the endpoint obeys
~~~math
 H_\alpha \ge
 \begin{cases}
   s\ln(m/s)-O_A(s),&0\le\alpha\le2,
   \\ \dfrac{\alpha}{2(\alpha-1)}s\ln(m/s)-O_A(s),&2<\alpha<\infty.
 \end{cases}
~~~
The first line follows by monotonicity from $H_2=-\ln C_{J,s}$. For the second use $\exp((1-\alpha)H_\alpha)=\sum_y p_y^\alpha\le P_{J,s}^{\alpha-2}C_{J,s}$, now with $p_y=N_y/\binom ms$. Both leading coefficients are sharp simultaneously for even $s=o(n)$ on the full antipodal word. The input count gives the first upper bound and the zero atom alone gives the second.
