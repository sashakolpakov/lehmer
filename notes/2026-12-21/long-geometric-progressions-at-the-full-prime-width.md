# Long geometric progressions at the full prime width

## A test with four powers at every prime

Take a prime of **$`m`$ bits**, let $y$ have order at least $m$ in $`\mathbb F_p^\times`$, and put

~~~math
 \begin{gathered}
 B_j=\sum_{i=0}^{j-1}\{0,y^i\},\qquad
 D_j=B_j-B_j,\qquad R_j=(D_j\setminus\{0\})/(D_j\setminus\{0\}),
 \\ t=\lfloor\sqrt m\rfloor,\quad \rho=10^{-6},\quad
 L=m-\lfloor m^{3/4}\rfloor,\qquad
                    \ln|B_t|\le\rho t .                             \tag{1}
 \end{gathered}
~~~

Use the integers $r=\lfloor m^{1/3}\rfloor$, $u=\lfloor m^{3/5}\rfloor$ and $v=\lceil 2m^{2/3}\rceil$. Test each $z$ of order greater than $m$ by

~~~math
               \boxed{\displaystyle
            z,z^r\in R_u,\qquad z^{r^2}\in R_v,\qquad z^L\in R_m.}    \tag{2}
~~~

**Theorem.** At every sufficiently large prime, (2) is equivalent to the existence of a single nonzero $a$ with

~~~math
                         a,az,\ldots,az^L\in D_m .
~~~

All the conclusions (2)–(5) of the [two-ratio theorem](two-ratios-and-all-the-long-geometric-progressions-in-a-binary-difference-set.md#a-finite-test-without-a-prescribed-stride) hold with $\mathcal Z$ the set passing (2). In particular the length of the longest geometric progression of distinct nonzero elements of $`D_m`$ is

~~~math
                 km+O(\sqrt m(\ln m)^7),\qquad
         1\le k\le\left(\frac{4\rho}{9}+o(1)\right)
                                \left(\frac{\ln t}{\ln\ln t}\right)^3. \tag{3}
~~~

The extra one between the number of steps and the number of terms is absorbed in the error. The integer $k$ is determined either by rounding the length divided by $m$ or by counting the slope classes in (2).

**Two powers on almost all primes.** Apart from at most $\exp((4\rho+o(1))m)$ primes of $m$ bits, uniformly in all eligible $y$, for slopes of order greater than $m$ we may replace (2) by just

~~~math
                               z,z^L\in R_m .                        \tag{4}
~~~

The exceptional proportion is exponentially small in the bit length.

## What survives at this prime size

As in the [quotient lift](two-ratios-and-all-the-long-geometric-progressions-in-a-binary-difference-set.md#lifting-two-unrelated-quotients), take a monic irreducible factor vanishing at $y$ modulo $p$ from the difference of two distinct words of length $t$ with equal reading. Its root $\beta$ is a unit of degree $`d<t`$, with $H=\ln M(\beta)\le\frac12\ln t$ by Parseval and Jensen. Each difference at length $t$ with nonzero value at $\beta$ has log absolute norm at most $tH+d\ln t=o(m)$, so the entire prefix partition lifts.

Here the order hypothesis needs a small check before the nontorsion bound. Independence of the first $d$ powers gives $`2^d\le |B_t|`$, hence $d\le\rho t/\ln 2$. A cyclotomic factor would have index at most $`2d^2<m`$, contradicting the order of $y$. Now (6) of the two-ratio theorem applies. In particular $H\le \rho$ and $H\gg(\ln\ln t/\ln t)^3$. All the required word equalities through $m$ lift since the log norm bound for differences of signed words is at most $`mH+d\ln(2m)<\ln p`$. The discriminant estimate there still gives a reduction of the whole ring of integers into $`\mathbb F_p`$ since $d\ln d+2(d-1)H=o(m)$.

For an equality between two products, each factor being a signed word of width $`j_i\le m`$, let $b$ bound the number of factors and $W$ the sum of their widths, on each side. A nonzero difference has log absolute norm at most

~~~math
                        W H+d(b\ln m+\ln2).                          \tag{5}
~~~

This follows from the same embedding bounds. We can therefore lift any such equality with $W\le 10m$ and $b\le 10m^{1/3}$ for all sufficiently large $m$. We also have a unique lift of each value in $`R_m`$ to a quotient in $F=\mathbb Q(\beta)$ by cross multiplication.

## Using intermediate powers

Suppose $z$ passes (2). Write $`\gamma_0,\gamma_1,\gamma_2,\gamma_3`$ for the quotient lifts of its four powers in increasing order of exponent. Then

~~~math
                \gamma_1=\gamma_0^r,\qquad
                \gamma_2=\gamma_1^r .
~~~

Indeed after clearing denominators each equality uses $r+1$ factors on each side with total width at most $ru+v=o(m)$. Next write $`L=c_0+c_1r+c_2r^2`$ with $`0\le c_0,c_1<r`$, $`c_2\le r+4`$ for large $m$. Then

~~~math
             \gamma_3=\gamma_0^{c_0}\gamma_1^{c_1}\gamma_2^{c_2}
                         =\gamma_0^L .
~~~

The first equality costs at most $3r+5$ factors of total width at most $`2ru+(r+4)v+m<10m`$ per side. Thus (5) suffices.

Writing $h$ for absolute logarithmic height we obtain $`Ld h(\gamma_0)\le mH+d\ln m`$ exactly as in (7) of the two-ratio theorem. Its [unit group argument](two-ratios-and-all-the-long-geometric-progressions-in-a-binary-difference-set.md#all-the-slopes-lie-on-one-line-in-the-unit-group) gives the same list

~~~math
         \beta=\xi\theta^k,\qquad
         \gamma_0=\zeta\theta^a,\qquad
           \xi,\zeta\in\mu(F),\qquad 1\le |a|\le k.                 \tag{6}
~~~

Here $\mu(F)$ is the group of roots of unity in $F$ and $\theta$ is primitive on the line of $\beta$ modulo $\mu(F)$. Write $`w=|\mu(F)|`$. We have $kw\ll H(\ln m)^3$.

Conversely, suppose $z$ gives a progression through $L$ without any prior ratio test. The first step gives its lift $\gamma$ as a quotient of two signed words of width $m$. Every subsequent step must use this very quotient by uniqueness. Thus $\gamma^L$ is also a quotient of two lifted signed words, from the endpoints. The same height estimate and (6) follow.

## Realizing every slope and checking the orders

Every element $\gamma=\zeta\theta^a$ from (6) reduces to a slope of order greater than $m$. More generally, for a ratio between slopes with distinct exponents the lifted unit is $\nu\theta^b$ with $`0<|b|\le2k`$ and $\nu\in\mu(F)$. If the residue has order $s$, the nonzero norm of $(\nu\theta^b)^s-1$ gives

~~~math
               \ln p\le d\ln2+\frac{s |b|}{k}H .                   \tag{7}
~~~

This gives $s>m$. It also proves distinctness of the steps through the upper endpoint in (9) of the two-ratio theorem for an individual slope, by taking $b=a$ in (7). In contrast, within each class the ratios have order at most $`w<m`$.

The [upper count by packing](two-ratios-and-all-the-long-geometric-progressions-in-a-binary-difference-set.md#an-upper-bound-from-the-two-ends) and [simultaneous lower count](two-ratios-and-all-the-long-geometric-progressions-in-a-binary-difference-set.md#filling-all-intermediate-positions-by-a-common-difference) there now apply unchanged. The only additional lifting in those arguments concerns adjacent steps with a known $\gamma$, with log norm bound $`mH+d\ln(2m)+2H<\ln p`$. Hence every listed slope supplies the asserted progression, with the counts and endpoint in that theorem.

It remains to see that these slopes all pass the shorter tests of (2). In the simultaneous construction take $j=\lfloor u/2\rfloor$. Its lower bound (10) exceeds one, since $kw d\ln(16j)\ll H\sqrt m(\ln m)^4=o(jH)$. For positive $a$ there is a nonzero signed sum $b$ of length $j$ such that $\gamma^i b$ is represented by a signed word of length at most $j+\lfloor ai/k\rfloor$ for every $i\ge0$ in the tested range. For $i=1,r$ this is at most $u$, and for $i=r^2$ it is at most $v$. Divide by $b$ to get the first three memberships. The last follows already from the progression through $L$. Invert the quotients to cover negative $a$. This proves the all-prime result.

## Removing two tests by counting exceptional primes

There are at most $t3^t$ possible algebraic numbers $\beta$, using the roots of all nonzero signed prefix polynomials. Retain only those with the degree and measure bounds above. In each such field the number of distinct lifted signed sums of width $m$ is at most

~~~math
                         \exp(\rho m+d\ln(8m))
~~~

by norm packing. Consider an input with (4). If its quotient lifts $a/b$ and $c/d'$ fail to satisfy $(a/b)^L=c/d'$, the prime $p$ divides the nonzero integer norm of

~~~math
                           a^L d'-b^L c .
~~~

There are at most $\exp((4\rho+o(1))m)$ candidate integers over all the above fields, since the four entries range over the lifted signed sums. By (5) each integer has log magnitude $O(m^2)$ and thus at most $O(m)$ distinct prime divisors of $m$ bits. Remove all these primes. This proves the stated exception bound. For the remaining primes, still restricting to slopes of order greater than $m$, the height estimate for $\gamma=a/b$ follows from its $L$-th power, so (6) follows from (4). The converse follows by taking two ratios in any progression.

## The missing integer test with no slope supplied

For each such prime and $y$ satisfying (1) let $M$ be the greatest number of terms in a geometric progression of distinct nonzero elements in $`D_m`$. The following are equivalent to uniform exponential binary growth.

* Some absolute constant bounds $M/m$ for every sufficiently large $m$ and every input.
* Some positive integer is absent from the values of $`\mathop{\mathrm{round}}(M/m)`$ at arbitrarily large bit lengths, over all inputs at those lengths.
* The number of slopes passing (2) with pairwise ratios of order above $m$ is bounded by an absolute constant.

Indeed, [the construction for each integer](two-ratios-and-all-the-long-geometric-progressions-in-a-binary-difference-set.md#which-integers-occur) uses one fixed unit at each prescribed integer, and its reductions occur at a positive fraction of primes of every sufficiently large bit length. Its proof still works at $m$ bits by (1) and the estimates above. Conversely a positive gap bounds $k$ by the ratio of $\rho$ to that gap. Thus (3) proves the equivalences. They continue to hold after restricting the original $y$ to orders between $\sqrt p$ and $(p-1)/2$ and deleting a vanishing fraction of the primes at each length. The last test also works with (4) after the specified deletions.

In particular, the open bound concerns a set of **ordinary signed subset sums at the bit length of the prime**. It imposes no condition on the choice of ratio of the progression being sought. The unconditional coefficient in (3) can still tend to infinity.
