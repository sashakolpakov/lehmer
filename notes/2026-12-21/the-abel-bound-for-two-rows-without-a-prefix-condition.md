# An Abel bound for ordinary binary sums without a prefix condition

## A finite result for ordinary sets

Let $p$ be an $m$-bit prime. Let $`y\in\mathbb F_p^\times`$ have order at least $m$. Use only the full set of ordinary subset sums,

~~~math
       B=\sum_{i=0}^{m-1}\{0,y^i\},\qquad S=\ln|B|,\qquad
       f(a)=\ln\frac{|B+aB|}{|B|}\quad(a\in\mathbb F_p^\times).
~~~

Assume $S\le\rho m$ for a sufficiently small absolute $\rho>0$. Put

~~~math
        U=\{a\in\mathbb F_p^\times:|B+aB|\le |B|^{3/2}\},\qquad
        q=1-1/m,\qquad
        F(z)=\frac{\sum_{j=1}^m q^{j-1} f(z^j)}
                       {\sum_{j=1}^m q^{j-1} j}.
~~~

Write $`h_m`$ for the smallest positive log Mahler measure of an algebraic unit of degree at most $m$. The testing sets and averages themselves require no algebraic input.

Put $s=S/m$, $L=\ln(1/s)$ and $\eta=(\ln L)/L$.

**Theorem.** At every sufficiently large prime under these hypotheses, with absolute implied constants,

* Every geometric progression of distinct elements of $U$ has at most $`1+(1+O(\eta)) S/h_m`$ terms.
* For every $z$ of order greater than $m$, $`F(z)\ge(1-O(\eta))h_m`$.
* If $F(z)\le 1.05 S/m$ for such a $z$, then **every** coefficient satisfies

~~~math
                        f(z^j)\ge (1-O(\eta)) j h_m
                               \qquad(1\le j\le m).                   \tag{1}
~~~

In the first assertion the initial term can be arbitrary. Uniformly one can replace $`1/h_m`$ in the upper bound by $O((\ln m/\ln\ln m)^3)$ by the [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md). The analogous lower bound for the average is $\gg(\ln\ln m/\ln m)^3$.

**Open finite question.** Is the maximum number of distinct terms in such a progression at most $`C_1 m`$ for an absolute $`C_1`$? Even a bound $`C_1 m`$ just for progressions $z,z^2,\ldots,z^r$ would suffice. Equivalently, is $`F(z)\ge c_1`$ for an absolute $`c_1>0`$? The last section proves the equivalences. The present bound has an unbounded factor.

The [earlier recovery theorem](one-abel-average-of-pairwise-intersections-determines-the-longest-progression.md) gives finer coefficient estimates and rounding under a small count on a short prefix. Here we impose no test at any smaller width. The set $U$ measures growth of two sumsets, so it also differs from the earlier set of quotients of signed sums.

## Lifting the ordinary set

Take $v=\ln\sqrt2+L/2$. Use $K,\delta,R$ for the cost, increase and set in the [common-field theorem](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#a-finite-statistic-at-the-full-width) at this threshold. The [support estimates (1)–(2)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-threshold-for-counting-the-whole-support) give, uniformly in the multiplier,

~~~math
                    K=S+O(\eta S),\qquad
                    \delta(a)=f(a)+O(\eta S).                       \tag{2}
~~~

In particular, for an absolute $C$ sufficiently large, put

~~~math
                 U'=\{a\in\mathbb F_p^\times:f(a)\le(1-C\eta) S\}.
~~~

Then $U\subseteq U'\subseteq R$ when $\rho$ is small enough. The threshold for the common-field result holds by (2).

Use the field $`F_0=\mathbb Q(\beta)`$ of degree $d$ and the lift $\ell$ supplied by that theorem. By its bounds (2) and (7), with $K^2/(vm)\ll\eta S$,

~~~math
        m h_m\le m\ln M(\beta)\le K,\qquad
              d h(\ell(a))\le f(a)+O(\eta S)\quad(a\in U').          \tag{3}
~~~

The group $\mu$ of roots of unity of $`F_0`$ has size $o(m)$ uniformly. Indeed the [relative height estimate](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) applied to $\beta$ gives $`\varphi(|\mu|)\ll (\ln m)^3`$ since $`[F_0:\mathbb Q(\mu)]=d/\varphi(|\mu|)`$ and $\ln M(\beta)$ is bounded. Thus $`|\mu|\ll(\ln m)^6`$ by the elementary totient bound $w\le 2\varphi(w)^2$.

## Repeating a small increase

The binary set $B$ is a translate of $-B$ by complementing all bits. Ruzsa's triangle inequality applied through the intermediate set $aB$ therefore gives

~~~math
           f(ab)\le f(a)+f(b),\qquad f(a^{-1})=f(a).
~~~

If $a\in U'$ and $n f(a)\le (1-C\eta)S$ for a positive integer $n$, every power through $a^n$ belongs to $U'$. The short product identities of the common-field theorem give $\ell(a^i)=\ell(a)^i$ inductively for all these powers. Hence

~~~math
                n d h(\ell(a))\le n f(a)+O(\eta S).
~~~

Take $n=\lfloor (1-C\eta)S/f(a)\rfloor\ge S/(4f(a))$ when $f(a)>0$, or arbitrary $n$ when $f(a)=0$. We obtain

~~~math
            \boxed{\displaystyle d h(\ell(a))
                       \le (1+O(\eta)) f(a)\quad(a\in U').}          \tag{4}
~~~

The error is now relative even when the increase is arbitrarily small compared with $S$.

Let $a,az,\ldots,az^N$ be distinct members of $U$. If $N\le m$ the claimed upper bound follows from (2) and (3). Otherwise the order of $z$ is greater than $m$. Put $\gamma=\ell(az)/\ell(a)$. All consecutive ratios lift to $\gamma$ by (3) of the common-field theorem applied to four members. Since $\gamma$ reduces to $z$ it is nontorsion by the bound on $`|\mu|`$. Its height satisfies

~~~math
       N d h(\gamma)=d h\big(\ell(az^N)/\ell(a)\big)
                \le (1+O(\eta))\big(f(az^N)+f(a)\big)
                \le (1+O(\eta)) S .
~~~

For any nontorsion element of $`F_0`$ one has $`d h(\gamma)\ge h_m`$. Indeed its own degree is at most $m$ and a nonunit has log measure at least $`\ln2>h_m`$ for $m\ge2$ by the golden ratio. This proves the first assertion.

## Recovering a lower bound at every exponent

Suppose $F(z)\le 1.05 S/m$, and write $`J=\{1\le j\le m:z^j\in U'\}`$. The hypothesis forces

~~~math
                         |J|\ge 2m/5,\qquad \gcd J=1 .              \tag{5}
~~~

Indeed for $`b_m=m^{-1}\sum_{j=1}^m q^{j-1}`$ and $`c_m=m^{-2}\sum_{j=1}^m j q^{j-1}`$ we have

~~~math
 b_m-1.05c_m\le\frac1m\sum_{j=1}^m q^{j-1}(1-f(z^j)/S)
           \le C\eta+\frac1m\sum_{j\in J} q^{j-1}.
~~~

The left side tends to $1-e^{-1}-1.05(1-2e^{-1})>0.35$. For fewer than $2m/5$ indices the final sum divided by $m$ is at most $`1-e^{-2/5}+o(1)<0.33`$. For a common divisor at least two it is at most $`(1-e^{-1})/2+o(1)<0.32`$, by comparison with the even indices. Choose $\rho$ small enough for $`C\eta<0.01`$.

Let $l=\max J$. By (5) every integer from zero to $l$ is a sum of at most 17 signed members of $J$. Indeed $J\bmod l$ has $`|J|`$ distinct residues including zero and generates the group. Along a shortest path in the undirected Cayley graph, balls of radius one around every third vertex are disjoint, each of size at least $`|J|`$. Thus eight steps suffice modulo $l$. At most nine copies of $l$ correct the representative in the integers.

For each such index $i$ lift $z^i$ by taking the corresponding product of the lifted powers from $J$. These products agree for different representations, agree with the given lifts on $J$, and multiply correctly for sums of indices still in range. Each check uses at most $51$ factors in the [short product identities (3)](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#a-finite-statistic-at-the-full-width). Thus there is a single $`\gamma\in F_0`$ reducing to $z$ with $\ell(z^j)=\gamma^j$ for $j\in J$.

As before $\gamma$ is nontorsion. For $j\in J$ apply (4), and outside $J$ use the definition of $U'$. Together they give

~~~math
       \boxed{\displaystyle
        f(z^j)\ge(1-O(\eta))\min\{S,j d h(\gamma)\}
                                 \quad(1\le j\le m).}                \tag{6}
~~~

We have $`d h(\gamma)\ge h_m`$ and $`S\ge (1-O(\eta)) m h_m`$ by (2)–(3). This proves (1) and hence the lower bound for $F(z)$ by averaging. When $F(z)>1.05 S/m$ that lower bound follows directly from (2)–(3).

There is additional rigidity. All the slopes satisfying the hypothesis of (1) use one primitive unit $\theta$ and have the form

~~~math
        \beta=\xi\theta^k,\qquad
        \gamma=\zeta\theta^b,\qquad
        \xi,\zeta\in\mu,\qquad k\ge1,\quad b\ne0 .
~~~

In fact $d h(\gamma)\le 3 S/m$ by (4) at $l\ge 2m/5$, so the lift is a unit. Choose $\rho$ so small that $\ln M(\beta)\le10^{-6}$ and $3 S/m\le 2\cdot10^{-6}$. The [two-height inequality and unit argument](two-ratios-and-all-the-long-geometric-progressions-in-a-binary-difference-set.md#all-the-slopes-lie-on-one-line-in-the-unit-group) apply in $`F_0`$ to every such lift. Consequently the number of these slopes for which $F(z)\le t$ is

~~~math
                        O\big(t(\ln m)^3\big).
~~~

Indeed $`|b|d h(\theta)\ll t`$ by averaging (6), since $j d h(\gamma)\le 3 S$ for all $j\le m$. Each $b$ gives at most $`|\mu|`$ slopes. The relative height estimate in the same argument gives $`|\mu|/(d h(\theta))\ll(\ln m)^3`$.

## Why either absolute bound suffices

If the infimum $`h_*`$ of positive log measures of algebraic units is positive, both absolute bounds follow. Conversely suppose $`h_*=0`$. For any fixed positive integer $b$ take a nontorsion unit $\alpha$ of least degree with $`0<H_0=\ln M(\alpha)<\rho/(2b)`$. Every positive power generates its field. Otherwise taking the norm down to the smaller power field gives a nontorsion unit of smaller degree and log measure at most $`H_0`$. The norm is nontorsion since some power of it is the corresponding power of $\alpha$ raised to the relative degree.

Take the [large-order reductions](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) of $\alpha^b$ at $m$-bit primes, giving $y$ of order greater than $\sqrt p$, and let $z$ be the reduction of $\alpha$. Both lie in the prime field since the fields agree and we may exclude finitely many primes. For this fixed unit and $b$, the norm bound on nonzero differences of binary words at $\alpha^b$ is $`\exp(m bH_0+O_\alpha(\ln m))<p`$. Therefore the full binary partition transfers. By the [volume lower bound and packing upper bound](two-ratios-and-all-the-long-geometric-progressions-in-a-binary-difference-set.md#lifting-two-unrelated-quotients),

~~~math
        mbH_0\le S\le mbH_0+O_\alpha(\ln m)\le\rho m .
~~~

In each embedding $\sigma$, the two-row sum at exponent $j$ has magnitude at most $`2m\max(1,|\sigma\alpha|)^{mb+j}`$. The same norm packing bound gives

~~~math
                f(z^j)\le j H_0+O_\alpha(\ln m).
~~~

Thus $`F(z)\le H_0+o(1)`$ and $z,z^2,\ldots,z^{\lfloor bm/3\rfloor}$ are distinct members of $U$ for all sufficiently large $m$ at these primes. Taking $b$ arbitrarily large proves both converses. The [equivalence with uniform exponential binary growth](abel-averages-of-four-dilates-in-prime-cycles.md#one-family-attaining-all-the-coefficients) now gives the finite criteria. Neither absolute bound follows yet from the degree-dependent estimates.
