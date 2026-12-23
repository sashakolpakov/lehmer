# Averaging only the middle position

The [integer three-position test](three-position-relations-without-padding-the-words.md#an-integer-test-on-the-original-positions) can fix the last position from the partition before counting any classes. One arithmetic mean of the log counts over the middle position suffices. The key estimate bounds the entire mean of the negative logarithms, including very small values at individual roots.

## A fixed last position

Take large $n$, fix **any** integer $N$ with $3n/4\le N\le n$ and $N\equiv1\pmod3$, and put

~~~math
       \mathcal M=\{m\in\mathbb Z:n/4\le m\le n/3,\ m\equiv1\pmod3\},
       \qquad B_m(T)=1+T^m+T^N .
~~~

Write $`\mathbb E_m`$ for the uniform average over $\mathcal M$. Let $P$ be monic integral with unit constant term, $`1\le d=\deg P<N`$ and log Mahler measure $H\le1$. Then

~~~math
 \boxed{\displaystyle
     \mathbb E_m\sum_{P(\alpha)=0}
        \ln^+\frac{\max(1,|\alpha|)^N}{|B_m(\alpha)|}\ll d .}          \tag{1}
~~~

Count roots with multiplicities. Since each normalized factor is at most three, in particular

~~~math
        \mathbb E_m\left|\ln|\mathrm{Res}(P,B_m)|-NH\right|\ll d .     \tag{2}
~~~

Here and throughout the implied constants are absolute. This permits taking even the largest admissible $N\le n$ in the [finite quotient estimate (4)](a-trinomial-at-comparable-length.md#the-logarithmic-cost-of-the-finite-quotient). In the notation there, for every $P\mid F\mid G$ that estimate and (2) applied to $F$ give

~~~math
        \mathbb E_m|L_F(N,m)-nH_F|\ll d_F+s^{1/20}X
                         \qquad(n-2\le N\le n).
~~~

We prove (1) for irreducible $P$. The general statement then follows by addition, since each irreducible factor has log measure at most one. In the proof $P$ can be cyclotomic. The [irreducible trinomials](a-trinomial-at-comparable-length.md#irreducibility-and-a-bounded-family-of-powers) have degree greater than $d$, so their resultants with $P$ are nonzero integers.

## Counting small factors at one root

For a root $\alpha$ write $(z,a)=(\alpha,m)$ if $`|\alpha|\le1`$, and $(z,a)=(1/\alpha,N-m)$ otherwise. The normalized factor is $`|1+z^a+z^N|`$. Both exponents belong to $[n/4,n]$. At $t$ above a sufficiently large absolute constant $`t_0`$ put $\epsilon=e^{-t}$. Count the $m$ satisfying

~~~math
                         |1+z^a+z^N|\le\epsilon .                    \tag{3}
~~~

There are none for $`t>NH+(d-1)\ln3=O(n)`$, by the nonzero integer resultant and the upper bound three for the other factors. Thus a count of $O(1)$ at each $t$ costs $O(1)$ per root after integration and division by $`|\mathcal M|\asymp n`$.

If there is a solution then $`2|z|^{n/4}\ge1-\epsilon`$, so $`|z|^n\gg1`$. If $`n(1-|z|)>\sqrt\epsilon`$, the count is $O(1+n\sqrt\epsilon)$. Indeed two qualifying exponents satisfy

~~~math
       |a-a'|(1-|z|)|z|^n
                \le \big||z|^a-|z|^{a'}\big|\le2\epsilon .
~~~

This also costs $O(1)$ per root.

Otherwise both powers have modulus $1+O(\sqrt\epsilon)$. Squaring $`|1+z^a|=1+O(\sqrt\epsilon)`$ gives $\Re z^a=-1/2+O(\sqrt\epsilon)$, so $z^a,z^N$ are within $O(\sqrt\epsilon)$ of the two different primitive cube roots of unity. Since $N+a$ is nonzero modulo three in either choice of $a$, the identity $(z^a)^N=(z^N)^a$ gives $1\ll n\sqrt\epsilon$ by comparison with those roots. Hence

~~~math
                              t\le10\ln n .                           \tag{4}
~~~

Let $r$ be the least positive return with $`|1-z^r|\le C_0e^{-t/2}`$, or infinity if none exists, for a sufficiently large absolute $`C_0`$. The difference of any two distinct qualifying exponents is a return in absolute value by (3) and $`|z|^n\gg1`$. The count is therefore at most $1+n/r$. When $r\ge e^{t/80}$ its contribution integrates to $O(1)$ per root after averaging.

## A single very short return at each root

It remains to consider

~~~math
              r\lt e^{t/80}\le n^{1/8},\qquad
              \eta=|1-z^r|\le C_0e^{-t/2}\le C_0 r^{-40}.            \tag{5}
~~~

If $\eta=0$, each power is an $`r`$th root of unity. Any such root different from a specified cube root is at distance at least $c/r$ from it. Thus the two approximations above would both be exact by (5) and large $`t_0`$, contrary to (3) having a nonzero factor.

For $\eta\ge n^{-1/2}$ divide the possible integers $a$ into progressions modulo $r$. Within each progression use blocks of $\lfloor c/\eta\rfloor$ successive entries, with $`c>0`$ a sufficiently small absolute constant. For $1\le l\le c/\eta$,

~~~math
                  |1-z^{rl}|\ge l\eta/2 ,
~~~

by summing the geometric progression, since $`|1-z^{rj}|\le j\eta`$. Within a block, (3) thus allows only $O(1+\epsilon/\eta)$ entries, using $`|z|^n\gg1`$. Across all progressions there are $O(r+n\eta)$ blocks. We can count all integers in the given range of $a$, disregarding the congruence on $m$. The count divided by $n$ is at most

~~~math
              O\left((r/n+\eta)(1+\epsilon/\eta)\right)
                         \ll n^{-3/8}+e^{-t/2}.
~~~

This integrates to $O(1)$ by (4).

Suppose now $`0<\eta<n^{-1/2}`$. For fixed $z$, at most **one** integer $r$ arises this way as $t$ varies. To see this, write $`z=|z|e^{2\pi i\theta}`$ and take $p$ nearest to $r\theta$. Then

~~~math
            1-|z|^r\le\eta,\qquad |\theta-p/r|\ll \eta/r .
~~~

The fraction must be reduced. Otherwise its denominator $h$ divides $r$ with $l=r/h\ge2$. For $`0\le j<l`$, one has $`|1-z^{hj}|=O(\eta)`$ by the two estimates and integrality of $phj/r$. Hence $`|1+z^h+\cdots+z^{(l-1)h}|\ge l/2\ge1`$, so $h$ is a return at the same tolerance, contradicting minimality. Two different reduced fractions with denominators at most $n^{1/8}$ differ by at least $n^{-1/4}$, which rules out the two approximations for large $n$.

For this one $r$, the length of the possible $t$ interval is bounded by

~~~math
             2\ln^+\frac{C_0 r^{-40}}{|1-z^r|}                     \tag{6}
~~~

using $`t>80\ln r`$ and (5). The count divided by $n$ is $O(1/r)$ here. When $`r>d`$ this costs $O(1)$ per root. In fact the resultant of $P$ with $T^r-1$ is nonzero by irreducibility and $`\eta>0`$, so $\ln(1/\eta)\le rH+(d-1)\ln2$. We now sum (6) with weight $1/r$ for $r\le d$.

## Truncated resultants through degree d

Write $`z_\alpha`$ for the preceding $z$ at each root. We claim

~~~math
   \sum_{\substack{1\le r\le d\\ P\nmid T^r-1}}\frac1r
       \sum_{P(\alpha)=0}\ln^+
          \frac{C_0r^{-40}}{|1-z_\alpha^r|}\ll d .                   \tag{7}
~~~

This suffices for (1) by the preceding counts and integration, since the interval $`0\le t\le t_0`$ costs $O(d)$. Each fixed bounded $r$ in (7) costs $O(d)$ by the same resultant bound, now summing the negative log parts over all roots and allowing $O(d)$ for the positive parts. For all remaining $r$ we have $`C_0r^{-40}\le1-e^{-1/r}`$. For $`|v|\le1`$ and $`0<b<1`$,

~~~math
           |1-bv|^2-b|1-v|^2=(1-b)(1-b|v|^2)\ge0 .
~~~

Hence $`\max(C_0r^{-40},|1-v|)\le e^{1/(2r)}|1-e^{-1/r}v|`$. Use this with $`v=z_\alpha^r`$ for the numerator of the truncated ratio $`\max(C_0r^{-40},|1-v|)/|1-v|`$. For the denominator use the resultant lower bound. With $`c_k=\sum_\alpha z_\alpha^k`$, the inner sum in (7) is bounded by

~~~math
        \frac d{2r}+rH+\sum_{l\ge1}e^{-l/r}|c_{rl}|/l .                \tag{8}
~~~

The first two terms cost $O(d)$ after weighting and summing. For the last one we use

~~~math
                   \sum_{k\ge1} e^{-k/d^2}|c_k|^2/k
                               \ll d\ln(2d).                          \tag{9}
~~~

Indeed exterior conjugation permutes the exterior roots, so in $`c_k`$ we may take $`z_\alpha=\alpha/\max(1,|\alpha|)^2`$. For distinct roots,

~~~math
      |1-z_\alpha\bar z_\beta|
          \ge \frac{|\alpha-\beta|}
                    {\max(1,|\alpha|)\max(1,|\beta|)} .
~~~

For a mixed pair this is equality. On either side separately use $`|1-u\bar v|\ge |u-v|`$ for points in the closed disk. Expanding the left side of (9) gives the sum over all ordered root pairs of $`-\ln|1-e^{-1/d^2}z_\alpha\bar z_\beta|`$. For distinct roots use the last two distance inequalities, and for diagonal terms use $1-e^{-1/d^2}\ge1/(2d^2)$. The resulting upper bound is

~~~math
       d\ln(2d^2)+\frac{d(d-1)}{2d^2}+2(d-1)H
                            -\ln|\mathrm{disc}(P)| .
~~~

The discriminant is a nonzero integer. This proves (9).

Let $\tau(k)$ count the positive divisors of $k$. The total Fourier error in (8) with weights $1/r$ is bounded by

~~~math
 \begin{aligned}
   \sum_{r\le d}\sum_{l\ge1} e^{-l/r}\frac{|c_{rl}|}{rl}
     &\le \sum_{k\ge1} e^{-k/d^2}\tau(k)\frac{|c_k|}{k}
     \\ &\ll\sqrt{d\ln(2d)}
           \left(\sum_{k\ge1}e^{-k/d^2}\frac{\tau(k)^2}{k}\right)^{1/2}
       \ll d^{3/4}\sqrt{\ln(2d)}\ll d .
 \end{aligned}
~~~

For the first step use $l/r=k/r^2$ when $k=rl$. For the last use $\tau(k)\ll k^{1/8}$, since $a+1\le p^{a/8}$ for primes $p\ge256$ and the finitely many smaller primes cost a bounded factor each. This proves (7) and finishes (1).

## The integer test with one arithmetic mean

At $n=2^i$ use the minimizing binary partition, $`D_n,S_i,s_i`$, integer span $R$, shortest collision length parameter $q$ and $w=n-q$ from the [test without padding](three-position-relations-without-padding-the-words.md#an-integer-test-on-the-original-positions). Thus $q$ is the least difference of the last and first occupied indices of a nonzero within-part difference. Fix

~~~math
                  N=\max\{j\le w:j\equiv1\pmod3\}.
~~~

For $m\in\mathcal M$ let $C(N,m)$ count the binary classes modulo the integer sum of $R$ and the group generated by $`e_j+e_{j+m}+e_{j+N}`$ for $`0\le j<n-N`$. Take

~~~math
      b_i=\mathbb E_m\frac{\ln(D_n/C(N,m))}{S_i}
                       \quad(s_i\le\tau),\qquad
      b_i=0\quad(s_i>\tau)
~~~

for large $i$ and a sufficiently small fixed $`\tau>0`$. The input is just the binary partition. Uniform exponential growth at the original bit length is equivalent to

~~~math
                    \boxed{\displaystyle\sup_{0\lt z<1}
                                \sum_i b_i z^i<\infty .}              \tag{10}
~~~

Indeed, write $P,F,X,s,\rho$ as in the [quantitative estimates (2)](three-position-relations-without-padding-the-words.md#the-quantitative-estimates), where $P$ is the lifted minimizing irreducible and $F$ is the gcd at width $w$. The chosen $N$ is at least $3n/4$ and $n-N\le q+2$. The [integer comparison (5)](three-position-relations-without-padding-the-words.md#a-finite-group-left-by-the-prefix-relations) and [torsion mean (7)](three-position-relations-without-padding-the-words.md#averaging-away-the-torsion) bound the mean log count from above. For the lower bound the comparison after (5) gives the binary count modulo $`(P,B_m)`$, whose logarithm differs from the log resultant by $O(s^{1/20}X)$ uniformly by the [finite quotient estimate (4)](a-trinomial-at-comparable-length.md#the-logarithmic-cost-of-the-finite-quotient). Apply (2) and use $`(n-N)H_P\le(q+2)s\ll sX`$ and $\deg P\ll s^\rho X$. This gives

~~~math
          nH_P-O(s^\rho X)
             \le\mathbb E_m\ln C(N,m)
             \le wH_F+O\big(s^\rho X+(n\ln n)^{2/3}\big).
~~~

These are precisely the two bounds used in the [series comparison](three-position-relations-without-padding-the-words.md#what-remains-in-the-series). Under failure the relative decreases have divergent sum and are bounded by a constant times $`b_i`$ plus an absolutely summable error. With a positive limiting rate the lower count bound gives summability of $`b_i`$. All coefficients are nonnegative, proving (10). The same argument allows a lower median at this one $N$ by Markov's inequality on each nonnegative error separately. Boundedness of the series remains open.
