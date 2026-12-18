# When the Abel limit commutes with growing prime size

This test uses only the numbers of different outputs of binary words. The generating polynomial has nonnegative coefficients summing to one. At a fixed prime it always takes the value one at the endpoint. If the prime size goes to infinity first, there are just two possibilities for the subsequent Abel limit.

## The finite statistic

For $2^{n-1}<p\le 2^n$ and $x\in\mathbb F_p^\times$, let $Y_t$ count the distinct remainders
~~~math
         U(T)\bmod (T-x)^t,\qquad U(T)=\sum_{i=0}^{n-1}b_i T^i,
                    \qquad b_i\in\{0,1\},
~~~
over $\mathbb F_p$. Thus $Y_0=1$, $Y_1$ counts the ordinary subset sums, and $Y_n=2^n$. Define
~~~math
      s_t=\frac{\ln Y_t}{n\ln 2},\qquad
      f_{p,x}(z)=\sum_{t=0}^{n-1}(s_{t+1}-s_t)z^t .
~~~
Each coefficient is the fraction of the total log support gained by reading one more Hasse derivative. For $0\le r<1$ we have the Abel identity
~~~math
                f_{p,x}(r)=(1-r)\sum_{t\ge1}s_t r^{t-1},              \tag{1}
~~~
where $s_t=1$ for $t\ge n$.

For large $n$ do the following.

1. At each prime choose $x$ of order above $8n^2$ minimizing $Y_1$. Such multipliers exist since there are primitive roots.
2. Keep the $k_n=\lceil 2^{n/2}\rceil$ primes with the smallest such $Y_1$, breaking both ties arbitrarily. Take $F_n$ to be the mean of $f_{p,x}$ on these selected pairs.

The choice uses only the ordinary reading. Keeping many primes controls exceptional reductions. In fact any $k_n=2^{\beta n+o(n)}$ with fixed $0<\beta<1$ works.

**Theorem.** Write $H_j$ for the minimum positive log Mahler measure of a nontorsion algebraic unit of degree at most $j$ and $`H_*`$ for the infimum over all degrees. Then
~~~math
 \boxed{\displaystyle
      \lim_{r\uparrow1}\liminf_{n\to\infty} F_n(r)
        =\lim_{r\uparrow1}\limsup_{n\to\infty} F_n(r)
        =\begin{cases}
           1 & H_*>0,
           \\ 0 & H_*=0 .
         \end{cases}}                                                 \tag{2}
~~~
A single endpoint derivative gives a finite test with two-sided bounds in [the last section](#a-first-derivative-with-two-sided-bounds). The positive case is [equivalent to uniform exponential growth of the ordinary support](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md) at every sufficiently large prime and every multiplier of order at least $n$. The following stronger statements hold.

* If $`H_*>0`$, the deficit in the inner lower limit is at most $`C(1-r)/H_*`$ for $0\le r<1$.
* If $`H_*=0`$, then $F_n$ tends to zero locally uniformly in the open disk and in mean square **on the unit circle**. This holds even for every individual polynomial selected in step 2, uniformly among the choices. For $d=\lfloor n/(\ln n)^4\rfloor$,
~~~math
   \begin{aligned}
         F_n(r)&\ll \min\{1,H_d/(1-r)^2\},
         \\ \int_0^{2\pi}|F_n(e^{i\theta})|^2\,\frac{d\theta}{2\pi}
                    &\ll \sqrt{H_d\ln(2/H_d)} .
   \end{aligned}                                                       \tag{3}
~~~
The same estimates apply to the selected individual polynomials for all sufficiently large $n$ in this case.

In particular one need only show that the circle integral stays bounded away from zero on **some unbounded sequence**. This is also necessary since under uniform growth even the constant coefficient is bounded below. The circle condition permits a large coefficient at a depth growing with $n$.

## Controlling the early coefficients and the circle integral

For any eligible pair, put $a=-(\ln\max_y\Pr(U(x)=y))/n$ under the uniform binary law. The [simultaneous support bound (8)](simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md#growth-at-several-derivatives-at-the-same-prime) and [one additional reading at every depth (1)](how-much-one-more-reading-can-reveal-at-every-prime.md) imply
~~~math
        s_t\ll t^2a,\qquad
        \max_{t\lt n}(s_{t+1}-s_t)\ll\sqrt{a\ln(2/a)}.                     \tag{4}
~~~
Indeed $Y_{t+1}/Y_t$ is the mean number of children of the nonempty classes at step $t$. The maximum over those classes bounds the mean. For $a$ bounded away from zero use $s_t\le1$. Use $s_t=1$ above width $n$ in the first inequality, valid since $a\ge(\ln2)/n$ by conditioning on all but the first bit.

Equation (1) now gives $f_{p,x}(r)\ll a/(1-r)^2$, using $(1-r)\sum_{t\ge1} t^2r^{t-1}=(1+r)/(1-r)^2$. The sum of squared coefficients is at most the largest coefficient because the coefficients form a probability distribution. By Parseval this gives the second estimate in (3) with $a$ in place of $H_d$. The first bound in (4) alone would allow the entire mass at a single late index and would give no decay on the circle.

To estimate $a$ at the selected pairs, take a monic minimal polynomial $P$ achieving $H_d$. The [moving prime count](the-size-of-the-abel-endpoint-ratio-at-growing-degree.md#one-polynomial-for-the-moving-lower-bound) gives at least $2^{n-o(n)}$ primes in this interval with a root of $P$ of order above $8n^2$. Increasing the cutoff from $2n^2$ to $8n^2$ changes only the constant in the polynomial loss there. At each such root, $Y_1$ is at most the number of values $U(\alpha)$ for a complex root $\alpha$ of $P$. We have
~~~math
                 \ln Y_1\le nH_d+O(d\ln n).
~~~
Indeed for each conjugate $\alpha_i$ place all values in the disk of radius $R_i=n\max(1,|\alpha_i|)^n$, using a real interval for real roots. Put $D=\deg P$, $R=(\prod_i R_i)^{1/D}$. Divide the coordinates by $R_i$. Distinct values differ by a nonzero algebraic integer of absolute norm at least one, so the scaled maximum distance over coordinates is at least $1/R$. Partition the unit intervals and disks into cells of diameter below $1/R$, using $O(R)$ cells for a real root and $O(R^2)$ per conjugate pair. The resulting product count is at most $C^D\prod_i R_i$, as claimed.

The selection rule therefore gives $a\le(\ln 2)s_1\le H_d+O((\ln n)^{-3})$ at every selected pair. The error is $o(H_d)$ by the [degree lower bound used in (5)](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing). This proves (3) by (4), also for the average by convexity. If $`H_*=0`$, this tends to zero at each fixed $r<1$, uniformly on $|z|\le r$ by coefficient positivity.

## A bound for the late coefficients

Write $H=H_{2n}$. For all sufficiently large $n$, outside $2^{o(n)}$ primes, simultaneously at **all** $x$ of order above $8n^2$ and every $t\ge1$, we have
~~~math
         \boxed{\displaystyle
           1-s_t\le C\exp\left(-c\min\{\exp(2tH),(\ln n)^6\}\right).}   \tag{5}
~~~
The constants are absolute. In particular the estimate holds up to the indicated cutoff even if the log measures tend to zero.

### Removing exceptional primes

Consider every primitive positive-leading integer polynomial $F$ of degree at most $2n$ and log measure at most $3\ln\ln n$. Its squarefree part has measure at most $(\ln n)^3$ by multiplicativity, so the [squarefree polynomial count](counting-squarefree-polynomials-up-to-polylogarithmic-mahler-measure.md) gives only $\exp(o(n))$ possibilities for that part. Discard primes dividing any of these squarefree discriminants, ignoring constants. This costs only $\exp(o(n))$ primes since the log absolute discriminant is $O(n\ln n)$ by the Vandermonde determinant. No leading coefficient is divisible by an $n$-bit prime since the coefficients in leading position are bounded by $(\ln n)^3$.

For each remaining prime, if $x$ has multiplicity $l>0$ in $\overline F$, a single irreducible factor of $F$ has exponent $l$ and reduces simply at $x$. This factor cannot be $T$ or cyclotomic. Indeed a conductor $q$ with $\varphi(q)\le2n$ satisfies $q\le 8n^2$ by $\varphi(q)\ge\sqrt{q/2}$, and a reduced root has order dividing $q$. If the factor is not a unit polynomial its log measure is at least $\ln2$ by its leading or constant coefficient. Consequently
~~~math
                           lH\le\ln M(F).                              \tag{6}
~~~
We use $H<0.17$ for large $n$ from the [degree-ten example](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure).

### A nonzero minimizing lattice would cost too much

It suffices to treat $t\le n$. Fix any $0<u<\min(tH,3\ln\ln n)$. For the ideal $I=(p,(T-z)^t)$ with integer $z$ lifting $x$, use the [minimizing lattice at threshold $u$](how-much-one-more-reading-can-reveal-at-every-prime.md#selecting-the-span). Suppose its greatest-rank minimizer at width $n$ is nonzero. The two paddings give a width $w\in[n,2n]$ and a nonzero minimizer
~~~math
             M=I\cap F\mathbb Z[T]_{\lt h},\qquad h=\mathop{\mathrm{rank}}M,
             \qquad\deg F=w-h,
~~~
with $F$ primitive, normalized to have positive leading coefficient. Put $`l=\mathop{\mathrm{ord}}_{T=x}\overline F`$, allowing zero. The index of $M$ in the full shift lattice of $F$ is $p^i$ with
~~~math
                            i=\min(h,(t-l)_+).
~~~
Indeed the cofactor of degree below $h$ must vanish to order at least $(t-l)_+$ after reduction, imposing exactly $i$ independent conditions.

Comparison of the objective with the zero lattice and Jensen's lower bound for every orthogonalized shift give
~~~math
                 h\ln M(F)+i\ln p\le\ln\det M\le hu.
~~~
Thus $F$ is covered by the exceptional-prime removal. Also $i<h$ since $u<\ln p$, so $t\le l+i$. Since $h\le2n$ we have $\ln p/h>H$. Now (6), valid also at $l=0$, gives
~~~math
               u\ge\ln M(F)+i(\ln p)/h\ge (l+i)H\ge tH,
~~~
a contradiction.

### Counting pairs instead of the largest class

The zero minimizer at width $n$ means every rank-$`j`$ sublattice of the kernel $\Lambda=I\cap\mathbb Z[T]_{\lt n}$ has determinant at least $e^{uj}$. Take $u$ up to its supremum, writing $v=\min(tH,3\ln\ln n)$. Then $e^{-v}\Lambda$ is weakly stable.

Two independent words give any particular signed difference $Z$ with probability $`2^{-n}2^{-\|Z\|^2}`$, where $Z$ has coefficients in $`\{-1,0,1\}`$. Hence by Cauchy–Schwarz and enlarging the sum,
~~~math
          Y_t^{-1}\le \Pr(U_1\equiv U_2\bmod (T-x)^t)
                          \le 2^{-n}\sum_{Z\in\Lambda} 2^{-\|Z\|^2}.
~~~
Use the [weakly stable Gaussian bound (2)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on $e^{-v}\Lambda$ with Gaussian parameter $e^{-v}/\sqrt{2\ln 2}$ in that notation. The sum is at most $(1-\exp(-c e^{2v}))^{-n}$ with $c=(\ln 2)/(2\pi\mathrm e)$. Taking logarithms proves (5).

## Beyond the unit circle

For every fixed $\lambda>0$ there is an unconditional uniform estimate
~~~math
                   \sup_{n\ \mathrm{large}} F_n(e^{\lambda H_{2n}})
                                    <\infty.                           \tag{7}
~~~
Since the coefficients are nonnegative, this controls the entire disk of that radius.

View $[z^j]f_{p,x}$ as the probability that a random index $J$ equals $j$, so $\Pr(J\ge t)=1-s_t$. First, at **every** prime in the selection we have $HJ\le C\ln n$. Indeed a pair of distinct words still agreeing at depth $t$ has signed difference of Mahler measure at most $\sqrt n$. By [the multiplicity estimate (2)–(3)](../../research/lehmer-mahler-measure/how-many-derivatives-distinguish-all-binary-power-words.md#one-native-factor-for-the-whole-partition) it has an irreducible unit factor vanishing modulo $p$ at $x$ with exponent at least $t-3n\ln n/\ln p$ when this is positive. That factor is noncyclotomic by the order restriction. Its log measure is at least $H$, giving
~~~math
             tH\le 3H n\ln n/\ln p+(\ln n)/2
~~~
whenever $s_t<1$. This suffices for the claim.

At the primes covered by (5), split the range of $HJ$ into intervals $[k,k+1)$ for integers $k\ge0$. When $1\le k\le 3\ln\ln n$, the probability of such a block is at most $C\exp(-c e^{2k})$ by applying (5) at $t=\lceil k/H\rceil$. Above $3\ln\ln n$ the entire remaining probability is at most $C\exp(-c(\ln n)^6)$, again by (5). Thus
~~~math
  \mathbb E\,e^{\lambda HJ}
        \le e^\lambda+C\sum_{k\ge1}\exp(\lambda(k+1)-c e^{2k})
                            +C n^{C\lambda}\exp(-c(\ln n)^6).
~~~
At the discarded primes use $e^{\lambda HJ}\le n^{C\lambda}$. Their fraction in the selected mean is at most $2^{o(n)}/k_n$, so their contribution tends to zero. This proves (7).

## Taking the limits

If $`H_*>0`$, (7) with $\lambda=1$ bounds the selected mean of $J$ by $`C/H_*`$, since $HJ\le e^{HJ}$ and $`H\ge H_*`$. For $0\le r<1$ the bound $1-r^J\le J(1-r)$ gives $`1-F_n(r)\ll(1-r)/H_*`$, proving (2) with the stated rate. In fact for every fixed $R>1$ equation (7) with $`\lambda=(\ln R)/H_*`$ gives boundedness at $R$.

If $`H_*=0`$, (3) shows that for each fixed $j$ the total coefficient mass through $j$ tends to zero. For example this mass is at most $2^j F_n(1/2)$. For fixed $R>1$ this implies $\liminf_n F_n(R)\ge R^{j+1}$ for every $j$. Consequently
~~~math
     \boxed{\displaystyle
       \begin{aligned}
        H_*>0&\quad\Longrightarrow\quad \sup_{n\ \mathrm{large}}F_n(R)<\infty
                   &&\text{for every fixed }R>1,
        \\ H_*=0&\quad\Longrightarrow\quad F_n(R)\to\infty
                   &&\text{for every fixed }R>1 .
       \end{aligned}}                                                  \tag{8}
~~~
Thus boundedness at $R=2$ along even one unbounded subsequence suffices. This is a finite integer inequality at each width. In fact summation by parts gives
~~~math
       F_n(2)=1+\frac{1}{k_n n\ln 2}
                \sum_{(p,x)\ \mathrm{selected}}\sum_{t=1}^{n-1}
                     2^{t-1}\ln\frac{2^n}{Y_t(p,x)} .
~~~
For an integer $C\ge1$, the condition $F_n(2)\le C$ can be checked by clearing denominators after exponentiation. The remaining question is whether a single such $C$ works for infinitely many widths. Equation (7) controls a radius that could shrink to one. It does not yet give a fixed radius larger than one.

For example, the same block estimate gives
~~~math
               \ln F_n(2)\ll H_{2n}^{-1}\ln(2/H_{2n}) .
~~~
Indeed take $\lambda=(\ln 2)/H_{2n}$ in the explicit estimates proving (7). We have $\lambda\ll(\ln n)^3$ by the degree lower bound already used, so the terms with factors $\exp(-c(\ln n)^6)$ and $2^{o(n)}/k_n$ still tend to zero after multiplication by $n^{C\lambda}$. In the sum use $\lambda k-(c/2)e^{2k}\ll\lambda\ln(2+\lambda)$ by maximizing over real $k\ge0$, and sum the remaining $\exp(-(c/2)e^{2k})$.

## A first derivative with two-sided bounds

There is also a test without the powers $2^{t-1}$. Allow **any** selection $\mathcal S$ of $k_n$ distinct primes in the interval and one multiplier of order above $8n^2$ per prime. Put
~~~math
   D_n=\max_{\mathcal S}\frac{1}{k_n}\sum_{(p,x)\in\mathcal S}f_{p,x}'(1)
       =\max_{\mathcal S}
           \frac1{k_n n\ln 2}\sum_{(p,x)\in\mathcal S}
                         \sum_{t=1}^{n-1}\ln\frac{2^n}{Y_t(p,x)} .
~~~
The equality follows by summing $\Pr(J\ge t)$ over $t\ge1$. Thus $D_n\le C$ is a lower bound on a product of integers for every allowed selection,
~~~math
              \prod_{(p,x)\in\mathcal S}\prod_{t=1}^{n-1}Y_t(p,x)
                       \ \ge\ 2^{k_n n(n-1-C)} .                       \tag{9}
~~~
Put $m=\lfloor n/(\ln n)^{10}\rfloor$. Then
~~~math
          \boxed{\displaystyle
           \frac{\ln 2}{2H_m}-\frac12-o(1)
             \le D_n \ll \frac1{H_{2n}}
                      \ll \left(\frac{\ln n}{\ln\ln n}\right)^3 .}      \tag{10}
~~~
The upper bound follows from (7) with $\lambda=1$ since $HJ\le e^{HJ}$ and the proof of (7) works uniformly over these selections.

For the lower bound, take a polynomial $P$ attaining $H_m$ and use the same moving prime count as above. We can select $k_n$ distinct primes and multipliers at which $P(x)=0\bmod p$. For any such root the reading at depth $t$ factors through reduction modulo $P^t$ over the integers. Write $L=H_m$ and $q=\deg P\le m$. We claim
~~~math
                   \ln Y_t\le ntL+O(qt^2\ln n)
                     \qquad (1\le t\le n).                            \tag{11}
~~~
To see this, group words by residue modulo $P^j$ for $0\le j<t$. Subtract a representative in each group, giving differences $Z=P^j B$. The different residues modulo $P^{j+1}$ inside this group are distinguished by the algebraic integers $B(\alpha)$ for $P(\alpha)=0$. At each root $\alpha_i$ the coefficient of $v^j$ in $Z(\alpha_i+v)$ gives
~~~math
        |B(\alpha_i)|\le
          \frac{n^{j+1}\max(1,|\alpha_i|)^n}{|P'(\alpha_i)|^j}.
~~~
The product of these bounds is at most $n^{q(j+1)}e^{nL}$ since the absolute discriminant is at least one. Apply the same norm packing as for $Y_1$ above. If the product of the radii is below one, only the zero algebraic integer is possible. Otherwise the log number of next readings is at most $nL+O(q(j+1)\ln n)$. Summing proves (11).

Now $K=\lfloor\ln 2/L\rfloor\ll(\ln n/\ln\ln n)^3$, and $qK^3\ln n/n\ll(\ln\ln n)^{-9}=o(1)$ by the choice of $m$. Summing only through $K$ gives
~~~math
             D_n\ge \sum_{t=1}^K(1-tL/\ln 2)-o(1)
                      \ge\frac{\ln 2}{2L}-\frac12-o(1),
~~~
where the last inequality follows by writing $\ln 2/L$ as its integer and fractional parts. This proves (10).

It follows that (9) with one absolute integer $C$ along any unbounded sequence of widths would suffice for the gap. All quantities in (9) are finite counts of remainders in prime fields. The bound in (10) still allows $D_n$ to grow without limit.
