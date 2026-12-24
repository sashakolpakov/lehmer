# Slow generators with fast products throughout a multiplicative box

## A rank test on a single prime cycle

Put $X=2^n$, $J=\ln n$, $B=\lfloor\sqrt n\rfloor$. For an $n$-bit prime $p$ and $`x\in\mathbb F_p^\times`$ put

~~~math
       A_m(x)=\sum_{i=0}^{m-1}\{0,x^i\},\qquad
       S_m(x)=\ln|A_m(x)|.
~~~

Given any fixed $`0<s<1/10`$, let $`k_p(s)`$ be the largest $k$ for which one can find $`x_1,\ldots,x_k`$ of order at least $n$ with

~~~math
 \begin{aligned}
         S_n(x_i)&\le s n \quad(1\le i\le k),
         \\ S_n\left(\prod_i x_i^{c_i}\right)&\ge(\ln2-s)n
           \quad\left(\begin{array}{l}
              c_i\in\mathbb Z,\quad |c_i|\le B,
              \\ \#\{i:c_i\ne0\}\ge2
           \end{array}\right).
 \end{aligned}                                                       \tag{1}
~~~

Allow $k=0$. One may require in addition that all binary sums of length $\lfloor n(\ln2-s)/\ln3\rfloor$ be distinct at every such product.

There is the elementary packing bound

~~~math
                 k_p(s)\le\frac{\ln(p-1)}{\ln(B+1)}
                     \le(2\ln2+o(1))\,\frac nJ .                     \tag{2}
~~~

Indeed all products with exponents $0,\ldots,B$ are distinct. A coincidence on one differing coordinate contradicts the order, and with at least two differing coordinates it contradicts (1) since $`S_n(1)=\ln(n+1)`$.

**Theorem.** If uniform exponential growth of ordinary binary subset sums fails, then for **every** fixed $s$ as above and every sufficiently large $n$,

~~~math
       \boxed{\displaystyle
          k_p(s)\gg_s n/J\quad\text{at}\quad \gg_s X/n
                          \text{ distinct primes}.}                 \tag{3}
~~~

In particular the order of magnitude in (2) is then attained even with the extra injectivity requirement. This makes an $o(n/\ln n)$ estimate for any one fixed $s$ on a density-one set of primes sufficient for the conjecture. Conversely, under uniform growth some $s>0$ admits no generators at all for sufficiently large $n$.

The construction has the additional constraint

~~~math
                      x_i^{q_i}=b
~~~

for a **common** $b$ and distinct primes $`q_i`$ each comparable to $n$. Thus every pair satisfies a short power equation. The [product theorem for inputs without such equations](../2026-12-22/ordinary-binary-growth-at-products-of-slow-multipliers.md#a-statement-entirely-in-the-prime-field) does not cover this situation. Here one can mix **all** the coordinates in (1), with every assignment of signs.

## Choosing the generators

Take a nontorsion unit $\alpha$ of degree $d$ and log measure $H$. Require that $\alpha$ is no $q$-th power in $K=\mathbb Q(\alpha)$ for any prime $q$. Such units exist with $H$ arbitrarily small under failure by the [choice of a maximizing unit](a-binary-collision-test-on-larger-composite-cosets.md#preserving-every-binary-collision-across-the-coset). We first work uniformly with

~~~math
       d\le J^{1/10},\qquad H\le1,\qquad
                          n/J\le T\le n/100.
~~~

There are $\gg X/(dn)$ primes in the bit interval with a reduction $b$ of $\alpha$ of order at least $\sqrt X/n^2$. Indeed use [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3) for the trivial extension $K/K$. The log conductor parameter is $O(d\ln(2d))$ by the power basis discriminant bound, and [Theorem 3.3](https://arxiv.org/pdf/1803.02823#page=12) puts any exceptional zero at distance at least $n^{-o(1)}$ from one. Thus the prime ideal count in the interval is $\gg X/n$. At most $d\sqrt X$ prime ideals have residue degree above one, and at most $d$ lie over each rational prime. The primes where a reduction has small order cost $O(X/n^5)$ by summing $iH+d\ln2$ through $i\le\sqrt X/n^2$ and dividing by $\ln(X/2)$.

Let $\mathcal P$ be the primes in $(T/2,T]$. We have

~~~math
         |\mathcal P|=(1/2+o(1))T/J,\qquad
         \ln\prod_{q\in\mathcal P}q=(1/2+o(1))T
~~~

by the prime number theorem. At all but $o(X/(dn))$ primes $p$ at most $\lceil T/J^2\rceil$ of them divide $p-1$. Indeed with $l=\lceil T/J^2\rceil$ the number of integers $`1<p<X`$ with at least $l$ such divisors is at most

~~~math
             X\binom{|\mathcal P|}{l}(2/T)^l
                   \le X\exp(-(1-o(1))T/J).
~~~

Keep all $`q_i\in\mathcal P`$ prime to $p-1$, and use the unique $`q_i`$-th root $`x_i`$ of $b$ in the prime field. Its order equals that of $b$.

For these $k=(1/2+o(1))T/J$ generators we have

~~~math
            \frac{S_n(x_i)}n\le
                       H+\frac{d T}{n}\ln(24n/T).                    \tag{4}
~~~

Indeed group the positions by residue modulo $`q_i`$. At a row of length $m$ the [embedding box bound](a-binary-collision-test-on-larger-composite-cosets.md#preserving-every-binary-collision-across-the-coset) gives at most $(8m)^d e^{mH}$ possible values at $\alpha$, hence also at $b$. Multiply and use $m\le3n/T$.

## The denominators of the mixed products

Count all possible coefficient lists on $\mathcal P$ before the primes dividing $p-1$ are omitted, using zero for an omitted coordinate. For a list supported on at least two primes, write

~~~math
          v=\prod_{c_q\ne0}q,\qquad
           e=\sum_{c_q\ne0}c_q\,v/q,\qquad
           \frac ev=\sum_{c_q\ne0}\frac{c_q}{q}.
~~~

Then $\gcd(e,v)=1$ since $`0<|c_q|\le B<q`$ on the support. We have $v>T^2/4>n$, and $`|e|\le n^2 v`$. Every output $z$ in (1) satisfies $z^v=b^e$.

Every complex root of

~~~math
                R(Z)=\prod_{\sigma:K\hookrightarrow\mathbb C}
                                  (Z^v-\sigma(\alpha)^e)
~~~

has degree at least $v$ over the rationals. Indeed, for $\gamma^v=\alpha^e$ take $m=[K(\gamma):K]$. A relative norm gives $\alpha^{em}$ as a $v$-th power in $K$. For each $q\mid v$ one must have $q\mid m$, since otherwise Bézout would make $\alpha$ a $q$-th power. Since $v$ is squarefree this gives $m=v$. The absolute degree is at least $m$ and the same reasoning applies at every conjugate. The polynomial $R$ is monic integral also for $`e<0`$ since $\alpha$ is a unit. Its log measure is $`|e|H`$.

In particular every nonzero binary word difference $F$ of width at most $n$ has a **nonzero** resultant with $R$. If $F(z)=0$ after reduction this resultant is divisible by $p$, since $Z^v-b^e$ divides the reduction of $R$. Its log modulus is at most

~~~math
                n|e|H+dv\ln n\le \exp((1/2+o(1))T).
~~~

The number of coefficient lists is at most $`(2B+1)^{|\mathcal P|}=\exp((1/4+o(1))T)`$. Thus for every nonzero $F$ the number of bit-interval primes at which it vanishes at **some** such product, counting over all reductions $b$, is bounded by

~~~math
                         \exp((3/4+o(1))T).                           \tag{5}
~~~

## All mixed products simultaneously

Take $`m_0=\lfloor(n\ln2-T)/\ln3\rfloor`$. Applying (5) to the fewer than $`3^{m_0}`$ nonzero signed differences of width $`m_0`$ excludes $O(Xe^{-T/5})$ primes. At all remaining primes the mixed products have no collision at this width.

For each $1\le m\le n$, average (5) over the difference of two independent fair binary words of length $m$, counting only pairs of distinct words. Thus the sum over primes of the probability that **any** mixed product gives equal values for these distinct words is at most $\exp((3/4+o(1))T)$. Outside $O(Xe^{-T/5})$ more primes, simultaneously in $m$, this probability is at most $e^T/X$ by Markov and a union bound. Consequently the probability $`C_m(z)`$ of equality at each individual mixed product satisfies

~~~math
           C_m(z)\le 2^{-m}+e^T/X,\qquad
           S_m(z)\ge-\ln C_m(z)\ge m\ln2-T-\ln2.                      \tag{6}
~~~

Cauchy–Schwarz gives the middle inequality. The exceptional prime counts are negligible compared with $X/(dn)$.

For (3) choose a fixed unit with $`H<s/2`$ and then a fixed $\eta>0$ sufficiently small with $\eta\le1/100$, $`\eta<s/2`$, $`d\eta\ln(24/\eta)<s/2`$. Take $T=\eta n$ and apply (4) and (6).

There is also a simultaneous limit. Given **any** $f(n)\to\infty$ with $f(n)\le J$, put $T=n/f(n)$ and choose the maximizing unit for $V(\lfloor f(n)^{1/10}\rfloor)$. Under failure this gives $H\to0$ and $d\le f(n)^{1/10}$. At $\gg X/(n f(n)^{1/10})$ primes all the generators have log support $o(n)$ by (4), yet every indicated mixed product has log support $n\ln2-o(n)$ by (6). Their number of generators is $(1/2+o(1))n/(f(n)\ln n)$. A strict order improvement in (2) for one fixed $s$ remains open.
